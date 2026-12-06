import numpy as np
import os, sys, ast
import shlex
base_dir = os.path.dirname(sys.executable)
if base_dir not in sys.path:
    sys.path.insert(0, base_dir)

# set path for Matplotlib config (e.g. ~/.matplotlib_cache)
mpl_cache_dir = os.path.expanduser('~/.matplotlib_cache')
if not os.path.exists(mpl_cache_dir):
    os.makedirs(mpl_cache_dir)

# set env var Mpl_CONFIGDIR 
os.environ['MPLCONFIGDIR'] = mpl_cache_dir

import pyvista as pv
import warnings
_XVFB_STARTED = False

import platform, re
if platform.system() != "Darwin":
    os.environ.update({
    'MESA_DEBUG': 'silent',
    'LIBGL_DEBUG': 'quiet',
    'EGL_LOG_LEVEL': 'fatal',
    'VTK_SILENT': '1',
    'QT_QPA_PLATFORM': 'offscreen',
    "LIBGL_ALWAYS_SOFTWARE": "1",
    })
    import vtk
    
    vtk.vtkObject.GlobalWarningDisplayOff()
    vtk.vtkLogger.SetStderrVerbosity(vtk.vtkLogger.VERBOSITY_OFF)
    pv.OFF_SCREEN = True
    pv.global_theme.allow_empty_mesh = True

from PySide6.QtGui import QColor
import matplotlib.pyplot as plt
from matplotlib import colormaps
from contextlib import redirect_stderr
from tqdm import tqdm # progress bar!!
import pyscf.tools.molden as molden_tools
from cclib.io import ccread
import psutil 
import subprocess
from pyscf import scf, lib, data, dft, gto 
from collections import defaultdict
import click # input during execution

import pickle, gzip

from nics import (SYMBOL_TO_Z, export_xyz, gen_bq_coords, draw_nics_shell_geometry,
                  generate_iso_surface_nics_points,
                  create_template_orca, create_template_nwchem, create_template_pyscf,
                  plot_nics_data, gen_bq_from_zmat, plot_tensor)

def ensure_headless_display():
    """
    Starts Xvfb safely on Linux only when 3D rendering is actually needed,
    preventing startup delays for non-rendering CLI tasks and missing-package crashes.
    """
    global _XVFB_STARTED
    if _XVFB_STARTED or platform.system() == "Darwin":
        return

    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=pv.PyVistaDeprecationWarning)
            pv.start_xvfb()
        _XVFB_STARTED = True
    except Exception:
        # Fallback if xvfb is not installed on the user's Linux machine;
        # PyVista will attempt standard offscreen rendering.
        pass

import contextlib
@contextlib.contextmanager
def silence_c_stderr():
    # redirects C-Level stderr (FD 2) to /dev/null (surpresses libGL/swrast error message)
    devnull = os.open(os.devnull, os.O_WRONLY)
    old_stderr = os.dup(2)
    try:
        os.dup2(devnull, 2)
        yield
    finally:
        os.dup2(old_stderr, 2)
        os.close(devnull)
        os.close(old_stderr)
class BatchMolData:
    """
    Handles the ultra-fast compression, storage, and binary ingestion 
    of trajectory NICS tensor datasets to eliminate multi-gigabyte I/O bottlenecks.
    """
    @staticmethod
    def write_bdf(filename, data_dict):
        """Compresses and dumps the structured core data into a binary file."""
        try:
            with gzip.open(filename, 'wb') as f:
                # protocol=pickle.HIGHEST_PROTOCOL ensures optimized byte serialization
                pickle.dump(data_dict, f, protocol=pickle.HIGHEST_PROTOCOL)
            return True
        except Exception as e:
            print(f"❌ Failed to archive binary checkpoint file: {str(e)}", file=sys.stderr)
            return False

    @staticmethod
    def load_bdf(filename):
        """Loads and decompresses the binary checkpoint directly back into memory within milliseconds."""
        with gzip.open(filename, 'rb') as f:
            return pickle.load(f)

class BdfCollector:
    def __init__(self, enabled, bdf_type, grid_topology="iso"):
        self.enabled = enabled
        self.bdf_type = bdf_type      # 'mo', 'spin', 'esp', 'spin-m'
        self.grid_topology = grid_topology
        self.atom_points = []
        self.atom_types = []
        self.surfaces = []

    @staticmethod
    def _pack_mesh(mesh, scalar_name=None):
        if mesh is None or mesh.n_points == 0:
            return None
        packed = {
            "vertices": np.asarray(mesh.points, dtype=np.float32),
            "faces": np.asarray(mesh.faces, dtype=np.int32)
        }
        if scalar_name and scalar_name in mesh.point_data:
            packed["scalars"] = np.asarray(mesh.point_data[scalar_name], dtype=np.float32)
        return packed

    def add_dual_mesh(self, atom_points, atom_types, mesh1, mesh2):
        """ 'mo' and 'spin' uses two phases pos & neg."""
        if not self.enabled:
            return
        self.atom_points.append(np.copy(atom_points))
        self.atom_types.append(np.copy(atom_types))
        self.surfaces.append({
            "pos": self._pack_mesh(mesh1),
            "neg": self._pack_mesh(mesh2)
        })

    def add_scalar_mesh(self, atom_points, atom_types, mesh, scalar_name):
        """ 'esp' und 'spin-m' has one density surface and scalars """
        if not self.enabled:
            return
        self.atom_points.append(np.copy(atom_points))
        self.atom_types.append(np.copy(atom_types))
        self.surfaces.append(self._pack_mesh(mesh, scalar_name=scalar_name))

    def save(self, o_file):
        if not self.enabled or not self.atom_points:
            return
        bdf_filename = f"{o_file}.bdf"
        data = MoleculeData(
            name=bdf_filename,
            atom_points=self.atom_points,
            atom_types=self.atom_types
        )
        data.energies=list(np.zeros(len(self.atom_points)))
        data.type = 'bdf'
        data.bdf_type = self.bdf_type
        data.grid_topology = self.grid_topology

        data.surfaces = self.surfaces

        if BatchMolData.write_bdf(bdf_filename, data):
            click.echo(f"💾 Storage Hygiene: Compiled binary checkpoint '{bdf_filename}' successfully written.")

class MoleculeData: #always call arguments by name! 
                    #no special order "*"
                    #e.g. obj=MoleculeData(atoms=atoms, type="molden")
    def __init__(self, *, name=None, atom_points=None, atom_types=None,
                 mol=None, mo_energy=None, mo_coeff=None, mo_occ=None,
                 orb_labels=None, spin=None, esp_mesh=None, tensor_list= None, nics_iso=None,
                 error = None):
        self.name=name
        self.atom_points=atom_points
        self.atom_types=atom_types
        self.mol=mol
        self.mo_energy=mo_energy
        self.mo_coeff=mo_coeff
        self.mo_occ=mo_occ
        self.orb_labels=orb_labels
        self.spin=spin
        self.esp_mesh=esp_mesh
        self.tensor_list = tensor_list
        self.nics_iso = nics_iso
        self.error = error

    @classmethod
    def from_molden(cls, filepath):
        short_name = os.path.basename(filepath)
        with open(os.devnull, 'w') as devnull:
                with redirect_stderr(devnull):
                    mol, mo_energy, mo_coeff, mo_occ, orb_labels, spin = molden_tools.load(filepath)
        mol.cart = False #####
        mol.build()
        atom_points = mol.atom_coords() * 0.529177 
        atom_types = [data.elements.charge(mol.atom_symbol(i))
                        for i in range(mol.natm)]
        return cls(
            name=short_name, 
            atom_points=atom_points,
            atom_types=atom_types,
            mol=mol,
            mo_energy=mo_energy,
            mo_coeff=mo_coeff,
            mo_occ=mo_occ,
            orb_labels=orb_labels,
            spin=spin,
            esp_mesh=None
        )
    @classmethod
    def fix_fchk_format(cls,filepath):
        import re
        import io    
        with open(filepath, 'r') as f:
            lines = f.readlines()
        fixed_lines = []
        for line in lines:
            # check and repair all lines containing data (if necessary)
            if line.startswith(" "):
                # look for number followed by sign (no e/E)
                # e.g.: 0.123-4.567 -> 0.123 -4.567
                line = re.sub(r'(\d)([+-]\d\.)', r'\1 \2', line)
                # Special case for 'lost' spaces with extreme exponents.
                # e.g.: 5.78e-02-4.48e-149 -> 5.78e-02 -4.48e-149
                line = re.sub(r'(e[+-]\d{2,3})([+-]\d\.)', r'\1 \2', line)
                
            fixed_lines.append(line)
            
        return io.StringIO("".join(fixed_lines))

    @classmethod
    def from_fchk(cls, filepath):
        
        # Apply fix
        fixed_file_stream = MoleculeData.fix_fchk_format(filepath)
        # 1. load data with cclib 
        data = ccread(fixed_file_stream)
        
        # 2. manually build PySCF molecule
        mol = gto.Mole()
        # Atoms from cclib (atomnos = atomic number, atomcoords in Angström)
        mol.atom = [[data.atomnos[i], data.atomcoords[-1][i]] for i in range(data.natom)]
        
        mol.basis = data.metadata.get('basis_set')

        mol.charge = data.charge
        mol.spin = data.mult - 1
        
        mol.cart = True 
        mol.build()

        n_ao_fchk = data.mocoeffs[0].shape[1]
        
        if mol.nao != n_ao_fchk:
            mol.cart = False
            mol.build()
            if mol.nao != n_ao_fchk:
                print(f"KRITISCH: Basis-Mismatch! PySCF AOs: {mol.nao}, FCHK AOs: {n_ao_fchk}")

        # 4. Data Extraction (Alpha/Beta Handling)
        is_uhf = len(data.homos) == 2
        if is_uhf:
            mo_coeff = [m.T for m in data.mocoeffs] # Transpose for (AO, MO)
            mo_energy = data.moenergies
            # Generate Occupation
            mo_occ = [np.zeros(len(e)) for e in mo_energy]
            mo_occ[0][:data.homos[0]+1] = 1.0
            mo_occ[1][:data.homos[1]+1] = 1.0
            orb_labels = [[f"Alpha MO {i}" for i in range(len(mo_energy[0]))],
                        [f"Beta MO {i}" for i in range(len(mo_energy[1]))]]
        else:
            mo_coeff = data.mocoeffs[0].T
            mo_energy = data.moenergies[0]
            mo_occ = np.zeros(len(mo_energy))
            mo_occ[:data.homos[0]+1] = 2.0
            orb_labels = [f"MO {i}" for i in range(len(mo_energy))]

        return cls(
            name=os.path.basename(filepath),
            atom_points=data.atomcoords[-1],
            atom_types=data.atomnos.tolist(),
            mol=mol,
            mo_energy=mo_energy,
            mo_coeff=mo_coeff,
            mo_occ=mo_occ,
            orb_labels=orb_labels,
            spin=mol.spin
        )

    @classmethod # ORCA Geo Parser
    def parse_orca_output(cls, file_path, bq_sym='He'):
        """
        Parses an ORCA .out/.log file for geometry optimization steps and energies.
        Uses robust line-by-line processing and recognizes the 'ANGSTROEM' unit label.
        """
        with open(file_path, 'r', encoding='utf-8', errors='ignore') as f:
            lines = f.readlines()

        trajectory_points = []
        atom_types = []
        energies = []

        in_coord_block = False
        step_points = []
        step_types = []

        for line in lines:
            stripped = line.strip()
            
            # 1. Extract energy values
            if "FINAL SINGLE POINT ENERGY" in line:
                tokens = stripped.split()
                energies.append(float(tokens[-1]))
            elif "Total Energy       :" in line or "E(tot)" in line:
                tokens = stripped.split()
                try:
                    energies.append(float(tokens[-1]))
                except ValueError:
                    pass

            # 2. Extract geometry blocks
            # FIX: Check only the prefix so that 'ANGSTROMS', 'ANGSTROM' 
            # and 'ANGSTROEM' are recognized consistently.
            # 2. Extract geometry blocks
            if "CARTESIAN COORDINATES" in line and "ANGSTR" in line.upper():
                in_coord_block = True
                step_points = []
                step_types = []
                continue

            # Process the current line while a coordinate block is active
            if in_coord_block:
                # FIX: End the block only after at least one atom has been read.
                # This prevents the separator below the header from terminating the block prematurely.
                if (stripped.startswith('-') or "CARTESIAN COORDINATES (A.U.)" in line) and len(step_points) > 0:
                    trajectory_points.append(step_points)
                    atom_types.append(step_types)
                    in_coord_block = False
                    continue
                    
                tokens = stripped.split()
                
                # A valid atom line starts with an element symbol followed by three coordinates.
                # Ignore separator lines consisting only of hyphens.
                if len(tokens) >= 4 and not tokens[0].startswith('-') and not tokens[0].isdigit():
                    sym = tokens[0]
                    if sym == bq_sym:
                        sym = 'Bq'
                    # Remove any numeric suffix from the element symbol, such as C1 -> C.
                    sym = re.match(r"([A-Z][a-z]?)", sym).group(1) if re.match(r"([A-Z][a-z]?)", sym) else sym
                    
                    z_val = SYMBOL_TO_Z.get(sym, 0)
                    
                    try:
                        coords = [float(tokens[1]), float(tokens[2]), float(tokens[3])]
                        step_types.append(z_val)
                        step_points.append(coords)
                    except ValueError:
                        # Ignore unrelated text lines.
                        pass
                else:
                    # Treat a blank line as the end of the block when no separator is present.
                    if not stripped and len(step_points) > 0:
                        trajectory_points.append(step_points)
                        atom_types.append(step_types)
                        in_coord_block = False

        # =====================================================================
        # MINIMUM SYNCHRONIZATION (the common length)
        # =====================================================================

        min_steps = min(len(trajectory_points), len(atom_types), len(energies))

        trajectory_points = trajectory_points[:min_steps]
        atom_types = atom_types[:min_steps]
        energies = energies[:min_steps]
        return list(atom_types), np.array(trajectory_points, dtype=float), energies

    @classmethod # ORCA NICS Parser
    def parse_orca_nics(cls, file_path, bq_sym='He'):
        """
        Parses NICS values and 3x3 tensor matrices in a single 
        sequential pass, independent of array indices.
        """
        nics_values = []
        tensor_list = []
        
        inside_summary_table = False
        
        # Flags and buffers for the tensor state machine
        inside_tensor_block = False
        tensor_rows = []

        with open(file_path, 'r', encoding='utf-8') as f:
            for line in f:
                clean_line = line.strip()
                if not clean_line:
                    continue

                # =====================================================================
                # BRANCH 1: PARSE THE ISOTROPIC SUMMARY TABLE
                # =====================================================================
                if "CHEMICAL SHIELDING SUMMARY" in clean_line:
                    inside_summary_table = True
                    continue

                if inside_summary_table and "PROPERTY" in clean_line:
                    inside_summary_table = False
                    # Do not use 'break'; the tensors are usually located elsewhere.

                if inside_summary_table:
                    parts = clean_line.split()
                    if len(parts) == 4:
                        atom_id, element, isotropic, anisotropy = parts
                        if element == bq_sym:
                            try:
                                # NICS = -Isotropic
                                nics_values.append(-float(isotropic))
                            except ValueError:
                                continue

                # =====================================================================
                # BRANCH 2: DYNAMIC PARSING OF THE 3x3 TENSOR MATRICES
                # =====================================================================
                # Step A: identify when the target nucleus block starts (e.g. "Nucleus  12He:")
                if "Nucleus" in clean_line and bq_sym in clean_line:
                    inside_tensor_block = True
                    tensor_rows = [] # Clear the buffer for the next three rows
                    continue
                    
                # Step B: when we are in the block and see the matrix start signal
                if inside_tensor_block:
                    if "Total shielding tensor (ppm):" in clean_line:
                        # The next three matching lines are the matrix rows.
                        continue 
                    
                    # Step C: collect the 3 rows sequentially
                    parts = clean_line.split()
                    if len(parts) == 3: # A valid matrix row contains exactly three numbers.
                        try:
                            row = [float(x) for x in parts]
                            tensor_rows.append(row)
                            
                            # Once all three rows of the 3x3 matrix have been collected:
                            if len(tensor_rows) == 3:
                                tensor_matrix = np.array(tensor_rows)
                                tensor_list.append(tensor_matrix)
                                
                                # Reset the state immediately and wait for the next nucleus.
                                inside_tensor_block = False
                        except ValueError:
                            # Reset the state if an invalid line appears.
                            inside_tensor_block = False
        return tensor_list, nics_values

    @classmethod # NWChem Geo Parser
    def parse_nwchem_output(cls,file_path, bq_sym='bq'):
        """
        Parses an NWChem output file for geometry optimization steps and energies.
        """
        with open(file_path, 'r', encoding='utf-8', errors='ignore') as f:
            content = f.read()

        # NWChem geometry blocks usually start with "Geometry \"geometry\""
        # and contain tables with "No.       Tag          Charge          X              Y              Z"
        coord_blocks = re.findall(
            r"Output coordinates in angstroms.*?\n\n(.*?)\n\n", 
            content, 
            re.DOTALL
        )
        
        # Capture NWChem energies (e.g. "Total DFT energy =" or "Total SCF energy =")
        energy_matches = re.findall(r"Total (?:DFT|SCF) energy\s+=\s+(-?\d+\.\d+)", content)
        energies = [float(e) for e in energy_matches]

        trajectory_points = []
        atom_types = []

        for block in coord_blocks:
            step_points = []
            step_types = []
            
            # Skip the table headers (lines with "---" etc.)
            lines = block.strip().split('\n')
            for line in lines:
                tokens = line.split()
                # Typical NWChem line: 1 C 6.00 0.000 0.000 0.000
                if len(tokens) >= 6 and tokens[0].isdigit():
                    sym = tokens[1]
                    if sym == bq_sym:
                        sym = 'Bq'
                    # Remove any numeric suffix from the element symbol, such as C1 -> C.
                    #sym = re.match(r"([A-Z][a-z]?)", sym).group(1)
                    
                    z_val = SYMBOL_TO_Z.get(sym, 0)
                    coords = [float(tokens[3]), float(tokens[4]), float(tokens[5])]
                    
                    step_types.append(z_val)
                    step_points.append(coords)
                    
            if step_points:
                trajectory_points.append(step_points)
                atom_types.append(step_types)
        # =====================================================================
        # FIX: OPTIMIERUNGS-SYNCHRONISATION (Der kleinste gemeinsame Nenner)
        # =====================================================================
        # Determine the exact number of valid synchronized steps.
        # Since energies, trajectory_points, and atom_types were filled asynchronously,
        # trim all three lists sharply to the common minimum!
        min_steps = min(len(trajectory_points), len(atom_types), len(energies))
        
        # Trim excess ghost blocks/energies from FREQ or SP
        trajectory_points = trajectory_points[:min_steps]
        atom_types = atom_types[:min_steps]
        energies = energies[:min_steps]

        # Return as a clean 2D Python list for the types and 3D NumPy array for the points
        return list(atom_types), np.array(trajectory_points, dtype=float), energies

    @classmethod # NWChem NICS Parser
    def parse_nwchem_nics(cls, file_path, bq_sym='bq'):
        """
        Parses isotropic NMR shielding values for all 'bq' atoms from NWChem.
        Returns a flat list of isotropic NICS values (NICS = -isotropic).
        """
        nics_iso_values = []
        tensor_list = []
        
        with open(file_path, 'r') as f:
            lines = f.readlines()
        
        for idx, line in enumerate(lines):
            # Locate the starting point of the bq atom
            # NWChem reduces all ghost atoms (e.g., bqH) to 'bq' in the shielding output.
            # Since only one Bq type is currently used, matching 'bq' is sufficient.
            if "Atom:" in line and 'bq' in line: # 
                try:
                    # Scan the next 15 lines for the keyword "isotropic"
                    for offset in range(1, 18):
                        check_line = lines[idx + offset]
                        if "isotropic =" in check_line:
                            # Example line: "           isotropic =      13.8832"
                            parts = check_line.split()
                            iso_value = float(parts[-1])
        
                            # Chemistry definition: NICS = -isotropic
                            nics_iso_values.append(-iso_value)
                            break
                    # 2. Search the lines directly under "Total Shielding Tensor"
                    tensor_start = None
                    for offset in range(1, 15):
                        if "Total Shielding Tensor" in lines[idx + offset]:
                            tensor_start = idx + offset + 1
                            break

                    if tensor_start is None:
                        continue

                    # 3. Read the 3 lines of the 3x3 matrix
                    row0 = [float(x) for x in lines[tensor_start].split()]
                    row1 = [float(x) for x in lines[tensor_start+1].split()]
                    row2 = [float(x) for x in lines[tensor_start+2].split()]

                    tensor_matrix = np.array([row0, row1, row2])

                    tensor_list.append(tensor_matrix)
                except (ValueError, IndexError):
                    continue
        return tensor_list, nics_iso_values

    @classmethod # PySCF NICS Parser
    def parse_pyscf_nics(cls, file_path, bq_sym='GHOST:He'):
        """
        Parses both the full molecular geometry and the 3x3 GIAO-NMR shielding tensors
        from the text output of the custom OrbVista-PySCF NICS script.
        Converts the user-defined bq_sym strictly back to 'Bq' for internal OrbVista compliance.
        """
        raw_points = []
        raw_types = []
        total_energy = 0.0
        
        tensor_list = []
        nics_iso = []

        with open(file_path, 'r') as f:
            lines = f.readlines()

        num_lines = len(lines)
        idx = 0

        while idx < num_lines:
            line = lines[idx]
            
            # =====================================================================
            # 1. PARSE TOTAL ELECTRONIC ENERGY
            # =====================================================================
            if "Electronic convergence achieved. Energy:" in line or "Total Energy =" in line:
                try:
                    total_energy = float(line.split()[-2])
                except (ValueError, IndexError):
                    pass
                idx += 1

            # =====================================================================
            # 2. PARSE MOLECULE GEOMETRY BLOCK
            # =====================================================================
            elif "####   Molecule Geometry" in line:
                idx += 2 # Skip the header borders to reach coordinate lines
                while idx < num_lines:
                    geo_line = lines[idx].strip()
                    if "####" in geo_line or geo_line == "":
                        break # End of geometry block
                    
                    tokens = geo_line.split()
                    if len(tokens) >= 4 and not tokens[0].startswith('-') and not tokens[0].isdigit():
                        sym = tokens[0]
                        
                        # === THE CRITICAL BQ SYNCHRONIZER ===
                        if sym == bq_sym:
                            sym = 'Bq'
                        else:
                            match = re.match(r"([A-Z][a-z]?)", sym)
                            sym = match.group(1) if match else sym
                        
                        z_val = SYMBOL_TO_Z.get(sym, 0)
                        
                        try:
                            coords = [float(tokens[1]), float(tokens[2]), float(tokens[3])]
                            raw_types.append(z_val)
                            raw_points.append(coords)
                        except ValueError:
                            pass
                    idx += 1
                idx += 1 # Advance past the geometry end banner safely

            # =====================================================================
            # 3. PARSE NICS SHIELDING TENSORS AND ISOTROPIC VALUES
            # =====================================================================
            # FIX: This block is now perfectly indented at the root level of the while-loop!
            elif "####   NICS Results" in line:
                in_nics_section = True
                
                # Explicit forward iteration prevents any infinite while-loop hangs
                for offset in range(1, num_lines - idx):
                    current_global_idx = idx + offset
                    if current_global_idx >= num_lines:
                        break
                        
                    res_line = lines[current_global_idx]
                    stripped_res = res_line.strip()
                    
                    # Check for the true table footer end
                    if "####" in stripped_res and len(tensor_list) > 0 and "NICS" not in stripped_res:
                        in_nics_section = False
                        break
                    
                    # Extract data blocks for the single Bq vertices
                    if "Ghost Atom" in stripped_res and "at Angstrom" in stripped_res:
                        try:
                            current_iso = None
                            matrix_start_idx = None
                            
                            for lookahead in range(1, 15):
                                check_idx = current_global_idx + lookahead
                                if check_idx >= num_lines:
                                    break
                                check_line = lines[check_idx].strip()
                                
                                if "Isotropic Shielding (sigma):" in check_line:
                                    iso_val = float(check_line.split()[-2])
                                    current_iso = -iso_val  # NICS = -isotropic
                                    
                                if "Full 3x3 GIAO Tensor Matrix" in check_line:
                                    matrix_start_idx = check_idx + 1

                            if current_iso is not None and matrix_start_idx is not None:
                                nics_iso.append(current_iso)
                                
                                r0_str = lines[matrix_start_idx].replace('[', '').replace(']', '').split()
                                r1_str = lines[matrix_start_idx+1].replace('[', '').replace(']', '').split()
                                r2_str = lines[matrix_start_idx+2].replace('[', '').replace(']', '').split()
                                
                                row0 = [float(x) for x in r0_str]
                                row1 = [float(x) for x in r1_str]
                                row2 = [float(x) for x in r2_str]
                                
                                tensor_matrix = np.array([row0, row1, row2])
                                tensor_list.append(tensor_matrix)
                                
                        except (ValueError, IndexError):
                            pass
                
                # Zaps the outer master loop cleanly into the parsed state
                idx = num_lines
                continue
                
            else:
                # Safe increment for standard lines to prevent frozen pointers
                idx += 1

        # Pack into single-frame list structures to match OrbVista's multi-step conventions
        atom_types_out = [np.array(raw_types, dtype=int)]
        atom_points_out = [np.array(raw_points)]
        energies_out = [total_energy]

        return atom_types_out, atom_points_out, energies_out, tensor_list, nics_iso

    @classmethod
    def from_log(cls, filepath, bq_sym):
        ext = os.path.splitext(filepath)[1].lower()
        base = os.path.basename(filepath)
        atom_types = []
        atom_points = []

        if ext in ['.out', '.log']:
            with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
                lines = f.read()
            # ---- ORCA BRANCH ----
            if "O R C A" in lines or "ORCA" in lines:
                has_nics = "Total shielding tensor (ppm):" in lines or "CHEMICAL SHIELDING SUMMARY" in lines
                
                if has_nics:
                    # get user 'Bq' NICS symbol
                    nics_symbol = bq_sym
                    # conversion of 'nics_symbol' to 'Bq' in 'parse_orca_output'
                    atom_types, atom_points, energies = MoleculeData.parse_orca_output(filepath, bq_sym=nics_symbol)
                    
                    # eliminate last redundant step; no slicing for Single Points
                    slice_end = -1 if len(atom_types) > 1 else None
                    synchronized_atom_types = [np.array(t, dtype=int) for t in atom_types][:slice_end]
                    
                    synchronized_atom_points = atom_points[:slice_end]
                    energies = energies[:slice_end]
                    tensor_list, nics_iso = MoleculeData.parse_orca_nics(filepath, bq_sym=nics_symbol)
                    return cls(
                        name=base, 
                        atom_types=synchronized_atom_types[0], 
                        atom_points=synchronized_atom_points[0], 
                        tensor_list=tensor_list,
                        nics_iso=nics_iso
                    )
                else:
                    return cls(error = "No NICS Data found")
            elif "Northwest Computational Chemistry Package" in lines or "NWChem" in lines:
                has_nw_nics = "Total Shielding Tensor" in lines or "isotropic =" in lines # NMR/NICS File detected
                if has_nw_nics:
                    # get user 'Bq' NICS symbol
                    nics_symbol = bq_sym
                    # conversion of 'nics_symbol' to 'Bq' in 'parse_orca_output'
      
                    atom_types, atom_points, energies = MoleculeData.parse_nwchem_output(filepath)
                    if len(atom_types) > 1:  # no slicing for Single Points!
                        atom_types = atom_types[1:-1]
                        atom_points = atom_points[1:-1]
                        energies = energies[1:-1]
                
                    synchronized_atom_types = [np.array(t, dtype=int).flatten() for t in atom_types]
                    synchronized_atom_points = [atom_points[i] for i in range(len(atom_points))]
                
                    tensor_list, nics_iso = MoleculeData.parse_nwchem_nics(filepath)
                    return cls(
                        name=base, 
                        atom_types=synchronized_atom_types[0], 
                        atom_points=synchronized_atom_points[0],
                        tensor_list=tensor_list, 
                        nics_iso=nics_iso
                    )   
                else:
                    return cls(error = "No NICS Data found")
            elif "PySCF NICS Calculation" in lines or "OrbVista" in lines:
                # get user 'Bq' NICS symbol
                nics_symbol = bq_sym
                # Directly parse geometry, energies and tensors in one clean sweep!
                atom_types, atom_points, energies, tensor_list, nics_iso = MoleculeData.parse_pyscf_nics(filepath, bq_sym=nics_symbol)
                
                # Wrap and synchronize the datatype layouts for the 2D/3D Slicing core
                synchronized_atom_types = [np.array(t, dtype=int).flatten() for t in atom_types]
                synchronized_atom_points = [atom_points[i] for i in range(len(atom_points))]
                
                return cls(
                    name=base, 
                    atom_types=synchronized_atom_types[0], 
                    atom_points=synchronized_atom_points[0], 
                    tensor_list=tensor_list, 
                    nics_iso=nics_iso
                )
            else:
                return cls(error = "No NICS Data found")
        else:
            return cls(error = "invalid file extension")

    @classmethod
    def from_xyz(cls, filepath):
        base = os.path.basename(filepath)
        atom_types = []
        atom_points = []
        energies = []

        with open(filepath, 'r') as f:
            lines = f.readlines()

        cursor = 0
        while cursor < len(lines):
            line = lines[cursor].strip()
            if not line:
                cursor += 1
                continue

            try:
                num_atoms = int(line)
                # --- Extract Energy from second line
                comment = lines[cursor + 1].strip()
                # Searches for float number also for scientific notation "E"
                energy_match = re.search(r"[-+]?\d*\.\d+([eE][-+]?\d+)?", comment)
                #energy_val = float(energy_match.group(0)) 
                if energy_match: 
                    energy_val = float(energy_match.group(0))
                else:
                    energy_val = 0.0
                energies.append(energy_val)

                # Read Atoms and Coordinates
                block = lines[cursor + 2 : cursor + 2 + num_atoms]
                types = []
                coords = []
                for entry in block:
                    parts = entry.split()
                    if len(parts) < 4: continue
                    symbol = parts[0].capitalize()
                    at_num = SYMBOL_TO_Z.get(symbol, 0)
                    types.append(at_num) 
                    coords.append([float(x) for x in parts[1:4]])

                atom_types.append(np.array(types))
                atom_points.append(np.array(coords))
                cursor += num_atoms + 2

            except (ValueError, IndexError):
                break

        return cls(name=base, 
                   atom_types=atom_types, 
                    atom_points=atom_points) #if isinstance(atom_points, list)

################### Plotting #####################################
def get_radius_by_group(atomic_number):
    # Definition of periods (Start, End): Radius
    groups = {
        (-3,0): 0.13, #Gh, Da, X, Bq
        (1, 1): 0.2,    # Hydrogen
        (2, 2): 0.2,    # Helium
        (3, 10): 0.35,   # 2. Period (Li to Ne)
        (11, 18): 0.45,  # 3. Period (Na to Ar)
        (19, 36): 0.55,  # 4. Period (K to Kr)
        (37, 54): 0.65,  # 5. Period (Rb to Xe)
        (55, 86): 0.75,  # 6. Period (Cs-Rn, incl. Pt, Au)
    }
    
    for (start, end), radius in groups.items():
        if start <= atomic_number <= end:
            return radius
    return 0.3  # Default

def draw_mol(atom_points, atom_types, cpk_colors):
    all_parts = []
    # create PolyData-Object from all points
    atoms_poly = pv.PolyData(atom_points)
    # add atom-tpye as scalar for coloring
    atoms_poly.point_data["colors"] = atom_types
    #sphere as template
    #sphere_source = pv.Sphere(radius=0.3, theta_resolution=20, phi_resolution=20)
    # color mapping:
    # glyph object contains original atom IDs, Lookup Table (LUT) can be used
    # loop over type  
    u_types = np.unique(atom_types)
    for atom_type in u_types:
        #color = [atom_type]
        mask = (atom_types == atom_type)
        if np.any(mask):
            color = cpk_colors.get(atom_type, "#FFFFFF")
            # fallback / protection: If hex code has 8 characters (#RRGGBBAA), shorten to 6 characters
            if isinstance(color, str) and color.startswith("#") and len(color) == 9:
                color = color[:7]  # remove last two digits
            
            sub_atoms = atoms_poly.extract_points(mask)
            r=get_radius_by_group(atom_type)
            sphere_source = pv.Sphere(radius=r, theta_resolution=20, phi_resolution=20)   
            glyphs = sub_atoms.glyph(geom=sphere_source, scale=False, orient=False)
            
            rgb = (np.array(pv.Color(color).float_rgb) * 255).astype(np.uint8)
            colors_array = np.tile(rgb, (glyphs.n_points, 1))
            glyphs.point_data["RGB"] = colors_array
            all_parts.append(glyphs)
    
    # --- Bonds as single net
    lines = []
    for i in range(len(atom_points)):
        type_i = int(atom_types[i])
        rad_i = cov_radii.get(type_i, default_radius)
        for j in range(i + 1, len(atom_points)):
            type_j = int(atom_types[j])
            rad_j = cov_radii.get(type_j, default_radius) 
            dist = np.linalg.norm(atom_points[i] - atom_points[j])
            bd_threshold = rad_i + rad_j + 0.6
            if 0.6 < dist < bd_threshold:
                # only indices of linked points are saved
                lines.append([2, i, j]) # 2: line conects two points      
    tubes = None
    if lines:
        # Create PolyData-Object for lines
        bonds_poly = pv.PolyData(atom_points)
        bonds_poly.lines = np.hstack(lines)
        # convert lines into tubes
        tubes = bonds_poly.tube(radius=0.06)
        # bond color
        bond_rgb = (np.array(pv.Color("lightgray").float_rgb) * 255).astype(np.uint8)
        tubes.point_data["RGB"] = np.tile(bond_rgb, (tubes.n_points, 1))
        all_parts.append(tubes)
    # merge all meshes
    if not all_parts:
        return None 
    combined = all_parts[0].merge(all_parts[1:])
    return combined

def draw_orb_molden(data_obj, orbital_index=0, spin_idx=0, iso_level=0.02,
                    nx = 50, ny = 50, nz = 50, padding = 3.0):
    visual_objects = [] # list object for mesh and color
    # extract coordinates
    # PySCF uses Bohr, Angstrom is needed for plotting
    atom_coords_angstrom = data_obj.mol.atom_coords() * 0.529177 # conversion Bohr -> Angström

    # set Grid boundaries (in Angström)
    padding = padding
    xmin, ymin, zmin = np.min(atom_coords_angstrom, axis=0) - padding
    xmax, ymax, zmax = np.max(atom_coords_angstrom, axis=0) + padding

    # calculate Grid points (resolution nxxnyxnz)
    x = np.linspace(xmin, xmax, nx)
    y = np.linspace(ymin, ymax, ny)
    z = np.linspace(zmin, zmax, nz)

    # PySCF eval_gto uses coordinates in Bohr
    coords_angstrom = lib.cartesian_prod([x, y, z])
    coords_bohr = coords_angstrom / 0.529177

    # GTO-Werte at points (AO = Atomic Orbitals)
    # "GTOval" selects automatically "spherical" or "cartesian" depending on mol object
    ao_values = data_obj.mol.eval_gto("GTOval", coords_bohr)

     # Select the correct MO coefficients (handle RKS vs UKS/UHF)
    if isinstance(data_obj.mo_coeff, (list, tuple)):
        # UHF/UKS: Select coefficients for the specific spin channel
        target_coeffs = data_obj.mo_coeff[spin_idx][:, orbital_index]
    else:
        # RHF/RKS: Only one set of coefficients exists
        target_coeffs = data_obj.mo_coeff[:, orbital_index]

    # MO = Linear combination of AO (Dot product)
    mo_values = np.dot(ao_values, target_coeffs)

    # prepare data for PyVista
    grid_values = mo_values.reshape(nx, ny, nz)

    # create structured Grid
    X, Y, Z = np.meshgrid(x, y, z)
    grid = pv.StructuredGrid(X, Y, Z)

    # assign grid values
    grid_values = mo_values.reshape((nx, ny, nz), order='F')
    grid_values = np.transpose(grid_values, (0, 2, 1)) 
    grid.point_data["values"] = grid_values.flatten()

    # create two Mesh object and assign names
    iso_pos = grid.contour([iso_level], scalars="values")
    iso_neg = grid.contour([-iso_level], scalars="values")

    visual_objects.append((iso_pos))
    visual_objects.append((iso_neg)) 
       
    return visual_objects

def mo_batch(new_data,orb_index,iso_level, nx=50, ny = 50, nz = 50, padding = 3, spin_idx=0):
    visual_objects_raw = draw_orb_molden(new_data, orbital_index=orb_index,spin_idx=spin_idx,
                    iso_level=iso_level, nx = nx, ny = ny, nz = nz, padding = padding)  
    orb_mesh = []
    if hasattr(visual_objects_raw, "n_blocks"):
    # convert MultiBlock object into mesh list
        visual_objects = [visual_objects_raw[i] for i in range(visual_objects_raw.n_blocks)]
    else:
    # it is already a list (or iterable object)
        visual_objects = list(visual_objects_raw)
    for i, item in enumerate(visual_objects):
        # in case draw_orb_molden returns Tupel (mesh, args)
        if isinstance(item, tuple):
            mesh, args = item
        else:
        # in case it returns Mesh directly
            mesh = item
            args = {}
        orb_mesh.append(mesh)
    mesh1 = orb_mesh[0]
    mesh2 = orb_mesh[1]  
    return mesh1, mesh2

def get_optimal_cores():
    # 1. macOS (Apple Silicon Check)
    if platform.system() == "Darwin":
        try:
            # Versuche die Performance-Kerne zu finden
            output = subprocess.check_output(['sysctl', '-n', 'hw.perflevel0.physicalcpu'], 
                                           stderr=subprocess.DEVNULL) 
            return max(1, int(output.strip()))
        except Exception:
            # in case sysctl fails
            pass

    # 2. Fallback for Windows, Linux and Intel-Macs
    # physical cores minus 1
    cores = psutil.cpu_count(logical=False) or os.cpu_count() or 2
    return max(1, cores - 1)

# stabilize orbital phase during animation!!
def fix_orbital_phase(current_coeffs, previous_coeffs):
# range(current_coeffs.shape[1]) number for orbitals
    overlaps = np.sum(current_coeffs * previous_coeffs, axis=0)
    current_coeffs[:, overlaps < 0] *= -1.0
    return current_coeffs

def get_validated_dm(mol, mo_coeff, mo_occ):
    # 1. UKS (Radical/Tupel) vs. RKS (Array)
    if isinstance(mo_occ, (list, tuple)):
        # mo_coeff[0] = Alpha-Orbitals, mo_occ[0] = Alpha-Occupation
        dm_a = scf.hf.make_rdm1(mo_coeff[0], mo_occ[0])
        dm_b = scf.hf.make_rdm1(mo_coeff[1], mo_occ[1])
        dm = dm_a + dm_b
        target_n = np.sum(mo_occ[0]) + np.sum(mo_occ[1])
    else:
        # RKS/RHF (Simple Array)
        dm = scf.hf.make_rdm1(mo_coeff, mo_occ)
        target_n = np.sum(mo_occ)
    
    # 2. Normalization (for Molden-Import)
    s = mol.intor('int1e_ovlp')
    current_n = np.trace(dm @ s)
    if not np.isclose(current_n, target_n, atol=1e-5):
        dm *= (target_n / current_n)
    return dm

def get_density_molden(data_obj, iso_val=0.001, nx = 50, ny = 50, nz = 50, padding = 4):
    mol = data_obj.mol
    to_ang = 0.529177249
    padding_ang = padding
    # 1. use Bohr for calculation
    at_coords_bohr = mol.atom_coords()
    pad_bohr = padding_ang / to_ang # convert padding
    
    mins = np.min(at_coords_bohr, axis=0) - pad_bohr
    maxs = np.max(at_coords_bohr, axis=0) + pad_bohr
    
    # 2. Grid Axes in Bohr
    x_b = np.linspace(mins[0], maxs[0], nx)
    y_b = np.linspace(mins[1], maxs[1], ny)
    z_b = np.linspace(mins[2], maxs[2], nz)
    
    # 3. Calculate Density (PySCF uses Bohr)
    coords_bohr = lib.cartesian_prod([x_b, y_b, z_b])
    ao_values = mol.eval_gto("GTOval", coords_bohr)
    dm = get_validated_dm(mol, data_obj.mo_coeff, data_obj.mo_occ)
    rho = dft.numint.NumInt().eval_rho(mol, ao_values, dm)
    
    # 4. PyVista Grid in Ångström 
    X, Y, Z = np.meshgrid(x_b * to_ang, y_b * to_ang, z_b * to_ang, indexing='ij')
    grid = pv.StructuredGrid(X, Y, Z)
    grid.point_data["rho"] = rho.reshape((nx, ny, nz), order='F').ravel(order='C')
    surf = grid.contour([iso_val], scalars="rho")
    surf = surf.decimate(0.01) 

    return surf, mol, dm

def draw_esp_molden(data_obj, iso_val=0.001, nx = 50, ny = 50, nz = 50, padding = 4):

    surf, mol, dm = get_density_molden(data_obj, iso_val=iso_val, nx=nx, ny=ny, nz=nz, padding=padding)
    to_ang = 0.529177249

    points_bohr = surf.points / to_ang
    
    # Electron Block
    # int1e_grids uses multiprocessing via C
    v_mat = mol.intor('int1e_grids', grids=points_bohr) # Form: (n_pts, n_ao, n_ao)
    # Extremely fast contraction via einsum 
    v_elec = -np.einsum('kij,ij->k', v_mat, dm)
    del v_mat # set RAM free
    # Nuclear Block (vectorized)
    at_coords = mol.atom_coords()
    at_charges = mol.atom_charges()
    # fast distance matrix w/o explicit loops
    diff = points_bohr[:, None, :] - at_coords[None, :, :]
    dists = np.sqrt(np.einsum('ijk,ijk->ij', diff, diff))
    v_nuc = np.sum(at_charges / dists, axis=1)
    # ESP
    total_esp = v_elec + v_nuc

    surf.point_data["ESP"] = total_esp

    return surf, "ESP"

def draw_spin(data_obj, iso_val=0.02, nx = 50, ny = 50, nz = 50, padding = 4):
    mol, mo_coeff, mo_occ = data_obj.mol, data_obj.mo_coeff, data_obj.mo_occ
    
    # Check if we have an unrestricted system (tuple/list for alpha and beta)
    if isinstance(mo_coeff, (list, tuple)):
        # UHF/UKS: Generate two density matrices and sum them up
        dm_alpha = scf.hf.make_rdm1(mo_coeff[0], mo_occ[0])
        dm_beta = scf.hf.make_rdm1(mo_coeff[1], mo_occ[1])
         # Re-normalization (use actual occupation)
        s = mol.intor('int1e_ovlp')
        target_a = np.sum(mo_occ[0])
        target_b = np.sum(mo_occ[1])
        
        # Apply correction for each spin 
        dm_alpha *= (target_a / np.trace(dm_alpha @ s))
        dm_beta *= (target_b / np.trace(dm_beta @ s))
    else:
        # RHF/RKS: Generate standard density matrix
        dm_alpha=scf.hf.make_rdm1(mo_coeff, mo_occ)
        dm_beta=dm_alpha

    to_ang = 0.529177249
    padding_ang = padding

    # 1. Calculation in Bohr 
    at_coords_bohr = mol.atom_coords()
    pad_bohr = padding_ang / to_ang # convert padding
    
    mins = np.min(at_coords_bohr, axis=0) - pad_bohr
    maxs = np.max(at_coords_bohr, axis=0) + pad_bohr
    
    # 2. Grid Axes in Bohr
    x_b = np.linspace(mins[0], maxs[0], nx)
    y_b = np.linspace(mins[1], maxs[1], ny)
    z_b = np.linspace(mins[2], maxs[2], nz)
    
    # 3. Calculate Density (PySCF uses Bohr)
    coords_bohr = lib.cartesian_prod([x_b, y_b, z_b])
    ao_values = mol.eval_gto("GTOval", coords_bohr)
    # --- Density ---
    rho_alpha = dft.numint.NumInt().eval_rho(mol, ao_values, dm_alpha)
    rho_beta = dft.numint.NumInt().eval_rho(mol, ao_values, dm_beta)
    rho_spin = rho_alpha -  rho_beta

    # 4. PyVista Grid in Ångström 
    X, Y, Z = np.meshgrid(x_b * to_ang, y_b * to_ang, z_b * to_ang, indexing='ij')
    grid = pv.StructuredGrid(X, Y, Z)
    grid.point_data["spin"] = rho_spin.reshape((nx, ny, nz), order='F').ravel(order='C')

    # create two Mesh object and assign names
    iso_pos = grid.contour([iso_val], scalars="spin")
    iso_neg = grid.contour([-iso_val], scalars="spin")

    visual_objects = [] # list object for mesh and color
    visual_objects.append((iso_pos))
    visual_objects.append((iso_neg)) 
       
    return visual_objects
    
def draw_spin_mapped(data_obj, iso_val=0.002, nx = 50, ny = 50, nz = 50, padding = 4):
    mol, mo_coeff, mo_occ = data_obj.mol, data_obj.mo_coeff, data_obj.mo_occ
    
    # Check if we have an unrestricted system (tuple/list for alpha and beta)
    if isinstance(mo_coeff, (list, tuple)):
        # UHF/UKS: Generate two density matrices and sum them up
        dm_alpha = scf.hf.make_rdm1(mo_coeff[0], mo_occ[0])
        dm_beta = scf.hf.make_rdm1(mo_coeff[1], mo_occ[1])
         # 2. Renormierung auf die physikalischen Besetzungszahlen
        s = mol.intor('int1e_ovlp')
        target_a = np.sum(mo_occ[0])
        target_b = np.sum(mo_occ[1])
        
        # Korrekturfaktor für jeden Kanal einzeln (wegen des Basis-Mismatchs)
        dm_alpha *= (target_a / np.trace(dm_alpha @ s))
        dm_beta *= (target_b / np.trace(dm_beta @ s))
    else:
        # RHF/RKS: Generate standard density matrix
        dm_alpha=scf.hf.make_rdm1(mo_coeff, mo_occ)
        dm_beta=dm_alpha

    to_ang = 0.529177249
    padding_ang = padding
    
    # 1. Calculation in Bohr 
    at_coords_bohr = mol.atom_coords()
    pad_bohr = padding_ang / to_ang # convert padding 
    
    mins = np.min(at_coords_bohr, axis=0) - pad_bohr
    maxs = np.max(at_coords_bohr, axis=0) + pad_bohr
    
    # 2. Grid Axes in Bohr
    x_b = np.linspace(mins[0], maxs[0], nx)
    y_b = np.linspace(mins[1], maxs[1], ny)
    z_b = np.linspace(mins[2], maxs[2], nz)
    
    # 3. Calculate Density (PySCF uses Bohr)
    coords_bohr = lib.cartesian_prod([x_b, y_b, z_b])
    ao_values = mol.eval_gto("GTOval", coords_bohr)
    # --- Density ---
    rho_alpha = dft.numint.NumInt().eval_rho(mol, ao_values, dm_alpha)
    rho_beta = dft.numint.NumInt().eval_rho(mol, ao_values, dm_beta)

    rho_spin = rho_alpha - rho_beta
    rho_total = rho_alpha + rho_beta # physical unit: e/Bohr^3

    # 4. PyVista Grid in Ångström 
    X, Y, Z = np.meshgrid(x_b * to_ang, y_b * to_ang, z_b * to_ang, indexing='ij')
    grid = pv.StructuredGrid(X, Y, Z)
    grid.point_data["spin_abs"] = rho_spin.reshape((nx, ny, nz), order='F').ravel(order='C')
    grid.point_data["total_rho"] = rho_total.reshape((nx, ny, nz), order='F').ravel(order='C')

    # create geometry based on physical density
    surf = grid.contour([iso_val], scalars="total_rho")
    surf = surf.interpolate(grid)

    # Polarization: in percentage of alpha-spin
    surf.point_data["mapped_data"] = surf.point_data["spin_abs"] / iso_val

    return surf, "mapped_data"

################# POV-Ray Export ###################################
def export_pov_mo(mesh1, mesh2, filename="test.inc", object_name="name", idx=0):
    #MeshObject
    # prepare 1. Mesh
    if mesh1.n_points > 0 and mesh1.n_cells > 0:
        mesh1 = mesh1.extract_surface(algorithm='dataset_surface').triangulate().compute_normals(cell_normals=False, point_normals=True)
        normals = mesh1.point_data["Normals"]
        verts = mesh1.points
        faces = mesh1.faces.reshape(-1, 4)[:, 1:]

        with open(filename, 'a') as f:
            f.write(f"#declare MeshObject_1_{idx} = mesh2 {{\n")
        
            # --- A. Vertex-Vector (coordinates) 
            f.write("  vertex_vectors {\n")
            f.write(f"    {len(verts)},\n")
            for v in verts:
                f.write(f"    <{v[0]:.6f}, {v[1]:.6f}, {v[2]:.6f}>,\n")
            f.write("  }\n")

            # --- B. Normal Vectors ---
            f.write("  normal_vectors {\n")
            f.write(f"    {len(normals)},\n")
            for n in normals:
                f.write(f"    <{n[0]:.6f}, {n[1]:.6f}, {n[2]:.6f}>,\n")
            f.write("  }\n")

            # --- C. Point Indices (Geometry) ---
            f.write("  face_indices {\n")
            f.write(f"    {len(faces)},\n")
            for face in faces:
                f.write(f"    <{face[0]}, {face[1]}, {face[2]}>,\n")
            f.write("  }\n")

            # --- D. Normal Indices (Smooting) ---
            f.write("  normal_indices {\n")
            f.write(f"    {len(faces)},\n")
            for face in faces:
                f.write(f"    <{face[0]}, {face[1]}, {face[2]}>,\n")
            f.write("  }\n")
        
            f.write("}\n")
    else:
    # in case of an empty mesh 
        with open(filename, 'a') as f:
            f.write(f"#declare MeshObject_1_{idx} = union {{ }}\n")

    # prepare 2. Mesh 
    if mesh2.n_points > 0 and mesh2.n_cells > 0:
        mesh2 = mesh2.extract_surface(algorithm='dataset_surface').triangulate().compute_normals(cell_normals=False, point_normals=True)
        normals = mesh2.point_data["Normals"]
        verts = mesh2.points
        faces = mesh2.faces.reshape(-1, 4)[:, 1:]

        with open(filename, 'a') as f:
            f.write(f"#declare MeshObject_2_{idx} = mesh2 {{\n")
            
            # --- A. Vertex-Vectors (coordinates)
            f.write("  vertex_vectors {\n")
            f.write(f"    {len(verts)},\n")
            for v in verts:
                f.write(f"    <{v[0]:.6f}, {v[1]:.6f}, {v[2]:.6f}>,\n")
            f.write("  }\n")

            # --- B. Normal-Vectors ---
            f.write("  normal_vectors {\n")
            f.write(f"    {len(normals)},\n")
            for n in normals:
                f.write(f"    <{n[0]:.6f}, {n[1]:.6f}, {n[2]:.6f}>,\n")
            f.write("  }\n")

            # --- C. Point-Indices (Geometry) ---
            f.write("  face_indices {\n")
            f.write(f"    {len(faces)},\n")
            for face in faces:
                f.write(f"    <{face[0]}, {face[1]}, {face[2]}>,\n")
            f.write("  }\n")

            # --- D. Normal-Indices (Smoothing) ---
            f.write("  normal_indices {\n")
            f.write(f"    {len(faces)},\n")
            for face in faces:
                f.write(f"    <{face[0]}, {face[1]}, {face[2]}>,\n")
            f.write("  }\n")
            
            f.write("}\n")
    else:
        # in case of an empty mesh
        with open(filename, 'a') as f:
            f.write(f"#declare MeshObject_2_{idx} = union {{ }}\n")
 
# combine all objects
    with open(filename, 'a') as f:
        f.write(f"""\
// Combine Atoms, Bonds and Mesh 
#declare {object_name}[{idx}] = union {{
    object {{AtomsGroup_{idx}}}
    object {{BondsGroup_{idx}}}
    object {{ MeshObject_1_{idx} texture {{ pigment {{ color color_pos filter trans }} finish {{OrbFinish}} }} }}
    object {{ MeshObject_2_{idx} texture {{ pigment {{ color color_neg filter trans }} finish {{OrbFinish}} }} }}
}}
// End of Section {idx}
        """)

def export_pov_esp(mesh,filename="test.inc", object_name="name", 
                   cmap_name="bwr", clim=[-0.02,0.02], idx=0):
    # 1. prepare Mesh Object
    mesh=mesh.mapper.dataset
    mesh = mesh.triangulate()
    verts = mesh.points
    faces = mesh.faces.reshape(-1, 4)[:, 1:]
    
    # 2. calculate colors (mapping of ESP values)
    # esp values in mesh.active_scalars 
    scalars = mesh.active_scalars
    norm = plt.Normalize(vmin=clim[0], vmax=clim[1])
    colormap = colormaps.get_cmap(cmap_name)
    
    # RGB colors for each Vertex (0.0 to 1.0 for POV-Ray)
    colors = colormap(norm(scalars))[:, :3] 

    # Calculate Normals in PyVista
    mesh = mesh.compute_normals(cell_normals=False, point_normals=True)
    normals = mesh.point_data["Normals"]

    with open(filename, 'a') as f:
        f.write(f"#declare MeshObject_{idx} = mesh2 {{\n")
        
        # Vertices
        f.write("  vertex_vectors {\n")
        f.write(f"    {len(verts)},\n")
        for v in verts:
            f.write(f"    <{v[0]:.6f}, {v[1]:.6f}, {v[2]:.6f}>,\n")
        f.write("  }\n")

        # Normal Vectors
        f.write("  normal_vectors {\n")
        f.write(f"    {len(normals)},\n")
        for n in normals:
            f.write(f"    <{n[0]:.6f}, {n[1]:.6f}, {n[2]:.6f}>,\n")
        f.write("  }\n")
        
        # Textures (Color per Vertex)
        f.write("  texture_list {\n")
        f.write(f"    {len(verts)},\n")
        for c in colors:
            # define Texture for each point
            f.write(f"    texture {{ pigment {{ color rgb <{c[0]:.4f}, {c[1]:.4f}, {c[2]:.4f}> filter trans }}  }}\n")
        f.write("  }\n")
        
        # Faces with Texture Interpolation
        f.write("  face_indices {\n")
        f.write(f"    {len(faces)},\n")
        for face in faces:
            # the three numbers following the Mesh Index <v1, v2, v3> 
            # are Textures for each Vertex, 
            # POV-Ray interpolates the color between Vertices
            f.write(f"    <{face[0]}, {face[1]}, {face[2]}>, {face[0]}, {face[1]}, {face[2]},\n")
        f.write("  }\n")
        
        f.write("}\n")

# combine all objects
    with open(filename, 'a') as f:
        f.write(f"""\
// Combine Atoms, Bonds and Mesh 
#declare {object_name}[{idx}] = union {{
    object {{AtomsGroup_{idx}}}
    object {{BondsGroup_{idx}}}
    object {{MeshObject_{idx}}}
}}
// End of Section {idx}
        """)

def export_pov_mol(points, atom_types, cpk_colors=None,filename="test.inc", idx=0):
    #AtomsGroup
    with open(filename, 'a') as f:
        f.write(f"//Begin of Section {idx}  \n")
        f.write(f"#declare AtomsGroup_{idx} = union {{\n")
        for i, pos in enumerate(points):
            val = int(atom_types[i])
            if val <= 0: break # skip invalid atomic numbers

            # Fetch the raw color entry from your global cpk_colors dictionary
            raw_color = cpk_colors[val]
            
            # --- FIX: DETECT AND RE-ORDER 8-DIGIT HEX STRINGS (RGBA -> ARGB) ---
            if isinstance(raw_color, str) and raw_color.startswith("#"):
                clean_hex = raw_color.lstrip('#')
                if len(clean_hex) == 8:
                    # Slices out RRGGBB from the front and AA from the back, 
                    # then rearranges it to Qt's expected #AARRGGBB format
                    rgba_to_argb = "#" + clean_hex[6:8] + clean_hex[0:6]
                    q_color = QColor(rgba_to_argb)
                else:
                    q_color = QColor(raw_color)
            else:
                # Standard X11 string names ("white", "darkgreen") are processed normally
                q_color = QColor(raw_color)
            
            if q_color.isValid():
                # Extract normalized float RGB values directly from the Qt Engine (0.0 to 1.0)
                r = q_color.redF()
                g = q_color.greenF()
                b = q_color.blueF()
                rgb_str = f"<{r:.4f}, {g:.4f}, {b:.4f}>"
            else:
                # Emergency fallback to magenta if an entry is completely unparsable
                rgb_str = "<1.0000, 0.0000, 1.0000>"

            atomic_num = int(atom_types[i])
            match atomic_num:
                case 1: # Hydrogen
                    rad_var = "atom_rad_h"
                case _ if 3 <= atomic_num <= 10: # 2nd period (He-Ne)
                    rad_var = "atom_rad_2"
                case _ if 11 <= atomic_num <= 18: # 3rd period (Na-Ar)
                    rad_var = "atom_rad_3"
                case _: # every other element
                    rad_var = "atom_rad_def"

            f.write(f"  sphere {{ <{pos[0]:.4f}, {pos[1]:.4f}, {pos[2]:.4f}>, {rad_var}\n")
            f.write(f"    pigment {{ color rgb {rgb_str} filter trans_atom }}\n")
            f.write("    finish { AtomFinish }\n")
            f.write("  }\n")
        f.write("}\n")
    #BondsGroup
    with open(filename, 'a') as f:
        f.write(f"#declare BondsGroup_{idx} = union {{\n")
        for i in range(len(points)):
            type_i = int(atom_types[i])
            rad_i = cov_radii.get(type_i, default_radius)
            for j in range(i + 1, len(points)):
                type_j = int(atom_types[j])
                rad_j = cov_radii.get(type_j, default_radius) 
                bd_threshold = rad_i + rad_j + 0.6
                dist = np.linalg.norm(points[i] - points[j])
                # Threshold for Bonds in Angstrom
                if 0.6 < dist < bd_threshold:
                    p1 = points[i]
                    p2 = points[j]
                    f.write(f"  cylinder {{ <{p1[0]:.4f}, {p1[1]:.4f}, {p1[2]:.4f}>, "
                            f"<{p2[0]:.4f}, {p2[1]:.4f}, {p2[2]:.4f}>, bond_rad\n")
                    f.write("    pigment { color rgb <0.7, 0.7, 0.7> filter trans_bd }\n")
                    f.write("    finish { BdFinish }\n")
                    f.write("  }\n")
        f.write("}\n")

def header_mo(rgb_pos,rgb_neg,o_file, obj_name, length,trans):
    with open(o_file, 'w') as f:
        f.write(f"""\
// ---- created with BatchMol {ver_no} by Dr. Tobias Schulz
// ---- MO Cube Object Object: #include "{o_file}" in povray
// ---- use "object{{{obj_name}[i]}}" in code
//declare molecule object array
#declare {obj_name} = array[{length+1}];
// ---- declare Variables
//
// ---- Orbital Mesh Section
// transparency and color
#declare trans = {trans}; 
#declare color_pos = rgb <{rgb_pos[0]:.3f}, {rgb_pos[1]:.3f}, {rgb_pos[2]:.3f}>;
#declare color_neg = rgb <{rgb_neg[0]:.3f}, {rgb_neg[1]:.3f}, {rgb_neg[2]:.3f}>;
// 1. defined presets for orbital finishes
#declare Fin_Std      = finish {{ phong 0.3 ambient 0.2 diffuse 0.6 }}
#declare Fin_Glassy   = finish {{ phong 0.9 specular 0.8 reflection 0.1 roughness 0.001 }}
#declare Fin_Metallic = finish {{ phong 0.5 metallic 0.7 brilliance 2.0 diffuse 0.3 }}
#declare Fin_Matte    = finish {{ phong 0.0 ambient 0.1 diffuse 0.8 }}
// 2. select active orbital finish
#declare OrbFinish = Fin_Glassy; 
        """)

def header_esp(o_file,obj_name, length,trans):
    with open(o_file, 'w') as f:
        f.write(f"""\
// ---- created with BatchMol {ver_no} by Dr. Tobias Schulz
// ----  MO Cube Object Object: #include "{o_file}" in povray
// ---- use "object{{{obj_name}[i]}}" in code
// Scalar_Bar is also available as "Colorbar"
//declare molecule object array
#declare {obj_name} = array[{length+1}];
// ---- declare Variables
//
//ESP Mesh Section Transparency
#declare trans = {trans}; 
        """)

def header_spin(rgb_pos,rgb_neg,filename, object_name, length,trans):
    with open(filename, 'w') as f:
        f.write(f"""\
// ---- created with BatchMol {ver_no} by Dr. Tobias Schulz
// Spin Density Object Object: #include "{filename}" into povray
//use "object{{{object_name}}}" in code
//declare molecule object array
#declare {object_name} = array[{length+1}];
// ---- declare Variables
//
//declare Variables
#declare trans = {trans}; //Mesh Transparency
#declare color_pos = rgb <{rgb_pos[0]:.3f}, {rgb_pos[1]:.3f}, {rgb_pos[2]:.3f}>;
#declare color_neg = rgb <{rgb_neg[0]:.3f}, {rgb_neg[1]:.3f}, {rgb_neg[2]:.3f}>;
// Pre-defined Finishes
// 1. Die Presets definieren (mit umschließenden finish-Klammern)
#declare Fin_Std      = finish {{ phong 0.3 ambient 0.2 diffuse 0.6 }}
#declare Fin_Glassy   = finish {{ phong 0.9 specular 0.8 reflection 0.1 roughness 0.001 }}
#declare Fin_Metallic = finish {{ phong 0.5 metallic 0.7 brilliance 2.0 diffuse 0.3 }}
#declare Fin_Matte    = finish {{ phong 0.0 ambient 0.1 diffuse 0.8 }}
// 2. Die Auswahl treffen (das macht dein Python-Export)
#declare OrbFinish = Fin_Glassy; 
//
        """) 

def header_spin_mapped(filename, object_name, length, trans=0.66):
    with open(filename, 'w') as f:
        f.write(f"""\
// ---- created with BatchMol {ver_no} by Dr. Tobias Schulz
// Mapped Spin Density Object: #include "{filename}" into povray
// use "object{{{object_name}}}" in code
// Scalar_Bar is also available as "Colorbar"
//declare molecule object array
#declare {object_name} = array[{length+1}];
//---- declare Variables
//
#declare trans = {trans}; //Mesh Transparency
//
        """)

def header_mol(o_file):
    with open(o_file, 'a') as f:
        f.write(f"""\
//
// ---- Atom and Bond Section
//transparency
#declare trans_bd = 0;
#declare trans_atom = 0;
//atom radius
#declare atom_rad_h = 0.24;
#declare atom_rad_2 = 0.35;
#declare atom_rad_3 = 0.42;
#declare atom_rad_def = 0.5;
#declare bond_rad = 0.08;
// predefined finishes:
#declare Fin_Glassy   = finish {{ phong 0.9 specular 0.8 reflection 0.1 roughness 0.001 }}
#declare Fin_Metallic = finish {{ phong 0.5 metallic 0.7 brilliance 2.0 diffuse 0.3 }}
#declare Fin_Matte    = finish {{ phong 0.0 ambient 0.1 diffuse 0.8 }}
// Define Bond Finishes
#declare Fin_Bd_Std = finish {{ phong 0.2 ambient 0.2 }}
// Select bond Finish
#declare BdFinish = Fin_Bd_Std;
// Definde Atom finishes
#declare Fin_Atom_Std = finish {{ phong 0.6 specular 0.4 ambient 0.2 }}
// select Atom Finish
#declare AtomFinish = Fin_Atom_Std;
        """)

def export_pov_colorbar(filename, cmap_name, clim, type, height=2.0, radius=0.08):
    """
    Creates Cylinder/Legend for ColorMapping v_min/v_max.
    """
    v_min, v_max = clim
    cmap = plt.get_cmap(cmap_name)
    num_samples = 10 
    
    # positional argument for text label
    text_offset_x = radius + 0.2
    font_name = "arial.ttf" # font must exist in POV-Ray path

    with open(filename, 'a') as f:
        f.write("\n// --- Colorbar with Labels ---\n")
        # 1. Cylinder
        f.write(f"#declare Bar = cylinder {{ <0, 0, 0>, <0, {height}, 0>, {radius}\n")
        f.write("  pigment { gradient y color_map {\n")
        for i in range(num_samples):
            frac = i / (num_samples - 1)
            rgba = cmap(frac)
            f.write(f"    [{frac:.3f} color rgb <{rgba[0]:.4f}, {rgba[1]:.4f}, {rgba[2]:.4f}>]\n")
        f.write(f"  }} scale <1, {height}, 1> }}\n")
        f.write("  finish { ambient 0.7 diffuse 0.3 }\n}\n")

        # 2. Text Label
        # text { ttf "font.ttf" "string" thickness, offset }
        label_min = f'text {{ ttf "{font_name}" "{v_min:.2f}" 0.05, 0 pigment {{ rgb 1 }} finish {{ ambient 1 diffuse 0 }} scale 0.35 }}'
        label_max = f'text {{ ttf "{font_name}" "{v_max:.2f}" 0.05, 0 pigment {{ rgb 1 }} finish {{ ambient 1 diffuse 0 }} scale 0.35 }}'
        if type == "esp": title = "ESP(Hartree)"
        elif type == "spin-m": title = "Spindensity (au)"
        elif type == "zz": title = "NICS_zz (ppm)"
        elif type == "iso": title = "NICS_iso (ppm)"
        elif type in {'dumbbell', 'ellipsoid'}: title = "NICS Tensor [ppm]"
        else: title = "Title"
        label_legend = f'text {{ ttf "{font_name}" "{title}" 0.05, 0 pigment {{ rgb 1 }} finish {{ ambient 1 diffuse 0 }} scale 0.35 }}'

        # 3. Combine Cylinder and Text Label
        f.write("#declare Colorbar = union {\n")
        f.write("  object { Bar }\n")
        f.write(f"  object {{ {label_min} translate <{text_offset_x}, 0, 0> }}\n")
        f.write(f"  object {{ {label_max} translate <{text_offset_x}, {height - 0.2}, 0> }}\n")
        f.write(f"  object {{ {label_legend} translate <0, {height + 0.4}, 0> }}\n")
        f.write("}\n")

#### BLENDER ColorBar/Scalebar ######
def create_3d_colorbar_group(v_min, v_max, mode, cmap_name, height=1.5, width=0.15):
    """
    Creates a compact 3D colorbar. 
    Height reduced from 3.0 to 1.5, width from 0.3 to 0.15.
    """
    visuals = [] 
    
    # =====================================================================
    # 1. Solid 3D Colorbar (TRUE VOLUMETRIC BOX FOR PERFECT SHADING)
    # =====================================================================
    # We construct the scale bar directly as a true 3D solid cuboid (Box).
    # This guarantees closed geometry and perfect color maps on ALL 6 sides!
    thick_box = pv.Box(bounds=(
        3.5, 3.505,          # X-Ausdehnung: Hauchdünne Dicke von 0.005 Einheiten
        -height/2, height/2, # Y-Ausdehnung: Die volle vertikale Höhe der Skala
        -width/2, width/2    # Z-Ausdehnung: Die Breite der Skala im Raum
    ))
    
    # Extract the clean flat NumPy points array of the 3D solid box
    box_points = thick_box.points
    
    # Linear interpolation of color values along the vertical Y-axis (box_points[:, 1])
    # This precisely maps the color gradient symmetrically onto every face!
    y_min, y_max = np.min(box_points[:, 1]), np.max(box_points[:, 1])
    norm_values = np.interp(box_points[:, 1], (y_min, y_max), (v_min, v_max))
    
    # Inject the flawless 3D scalar mapping directly into the object attributes
    thick_box.point_data["cb_scalars"] = norm_values
    
    # Material name remains fully intact for your automatic Blender emission shader loops
    visuals.append((thick_box, "scale_bar_emit", {
        "scalars": "cb_scalars", 
        "cmap": cmap_name, 
        "clim": [v_min, v_max]
    }))

    # 2. Labels (Smaller text)
    label_args = {"color": "white", "smooth_shading": True}
    text_scale = 0.06  # Reduced from 0.25
    text_depth = 0.01
    
    # v_min Label (bottom)
    txt_min = pv.Text3D(f"{v_min:.2f}", depth=text_depth)
    txt_min.scale(text_scale)
    # Positions adjusted for smaller height
    txt_min.translate([3.7, -height/2, 0])
    visuals.append((txt_min, "lbl_min_emit", label_args))
    
    # v_max Label (top)
    txt_max = pv.Text3D(f"{v_max:.2f}", depth=text_depth)
    txt_max.scale(text_scale)
    txt_max.translate([3.7, height/2 - 0.1, 0])
    visuals.append((txt_max, "lbl_max_emit", label_args))
    
    # Title (above)
    if mode == "esp":
        title_str = "ESP [a.u.]"
    elif mode == "spin-m":
        title_str = "Spin [a.u.]"
    elif mode == "zz":
        title_str = "NICS_zz [ppm]"
    elif mode == "iso":
        title_str = "NICS_iso [ppm]"
    elif mode in {'ellipsoid', 'dumbbell'}:
        title_str = "NICS Tensor [ppm]"

    txt_title = pv.Text3D(title_str, depth=text_depth)
    txt_title.scale(text_scale * 1)
    txt_title.translate([3.4, height/2 + 0.2, 0])
    visuals.append((txt_title, "lbl_title_emit", label_args))
    
    return visuals

### BLENDER Script (Orbitals) #####
def generate_blender_script(path):
    """
    Generates a companion Blender Python script for Multi-File GLB export.
    Frozen State: Correct sorting under Trajectory_Control, Slot-Logic, 
    and robust Constant Interpolation.
    """
    script_path = os.path.splitext(path)[0] + "_setup.py"
    current_path = os.getcwd().replace("\\", "/") 
    
    blender_script = f"""# created with BatchMol {ver_no} (C) 2026 by Dr. Tobias Schulz
# ==============================================================================
# USER GUIDE for BatchMol Blender Animation (Multi File Mode)
# ==============================================================================
# (A) Run this Script within Blender
#
# 1. GLOBAL VISUAL CONTROL: 
#    This script links all imported meshes to "MASTER" materials in your template.
#    Edit these materials in the 'Material Properties' tab to update ALL frames:
#    - 'MASTER_Molecule'  -> Controls atoms and bonds (mol_***)
#    - 'MASTER_Orb_Pos'   -> Controls positive lobes (orb_pos_***, spin_pos_***)
#    - 'MASTER_Orb_Neg'   -> Controls negative lobes (orb_neg_***, spin_neg_***)
#
# 2. RETAINING COLORS (CPK):
#    'MASTER_Molecule' uses 'Vertex Colors' (Color Attributes).
#    In the Shader Editor, ensure a 'Color Attribute' node is connected to the 
#    'Base Color' and 'Emission Color' of the Principled BSDF.
#
# 3. POSITIONING:
#    Select the 'TRAJECTORY_CONTROL' (Empty) to move, rotate, or scale the 
#    entire animation sequence simultaneously over your scene.
#
# (B) CLEANUP
#    Manual cleanup of empty objects neccessary
#    Search for e.g. 'Camera Node***' in Outliner -> Select all (A) 
#    -> Right Click -> 'Delete Hierarchy'. This removes Cameras but keeps Meshes.
# ==============================================================================

import bpy, os, re

# --- Settings ---
path_to_glb = "{current_path}"
protected = ["Camera", "Plane", "Cylinder", "Sun", "World", "TRAJECTORY_CONTROL", "MASTER", "DUMMY"]

# 1. Setup Controller
if "TRAJECTORY_CONTROL" not in bpy.data.objects:
    cntrl = bpy.data.objects.new("TRAJECTORY_CONTROL", None)
    bpy.context.collection.objects.link(cntrl)
else:
    cntrl = bpy.data.objects["TRAJECTORY_CONTROL"]

# 2. File Discovery
files = sorted([f for f in os.listdir(path_to_glb) if f.endswith(".glb")])
frame_files = [f for f in files if "scalebar" not in f]

# 3. Import Loop
for i, filename in enumerate(frame_files):
    filepath = os.path.join(path_to_glb, filename)
    bpy.ops.import_scene.gltf(filepath=filepath)
    
    # Track imported objects
    new_objs = [o for o in bpy.context.selected_objects]
    # Sort them by their internal Blender name (mesh_0, mesh_1...)
    new_objs.sort(key=lambda o: [int(c) if c.isdigit() else c.lower() for c in re.split('(\\\\d+)', o.name)])
    
    current_frame = i + 1 

    # Only care about Meshes for materials and animation
    meshes_in_file = [o for o in new_objs if o.type == 'MESH']
    
    for slot_idx, obj in enumerate(meshes_in_file):
        # A) Material Assignment (Slot Logic)
        m_names = ["MASTER_Molecule", "MASTER_Orb_Pos", "MASTER_Orb_Neg", "MASTER_Surface"]
        if slot_idx < len(m_names):
            mat = bpy.data.materials.get(m_names[slot_idx])
            if mat:
                obj.data.materials.clear()
                obj.data.materials.append(mat)
                obj.color = mat.diffuse_color

        # B) Parenting & Animation
        obj.parent = cntrl
        
        # Keyframe Sequence
        obj.scale = (0,0,0)
        obj.keyframe_insert(data_path="scale", frame=current_frame - 1)
        
        # Show only real geometry (Dummies stay hidden)
        if len(obj.data.vertices) > 1:
            obj.scale = (1,1,1)
        obj.keyframe_insert(data_path="scale", frame=current_frame)
        
        obj.scale = (0,0,0)
        obj.keyframe_insert(data_path="scale", frame=current_frame + 1)
        
        # C) Robust Constant Interpolation
        if obj.animation_data and obj.animation_data.action:
            action = obj.animation_data.action
            if hasattr(action, "fcurves"):
                for fc in action.fcurves:
                    for kp in fc.keyframe_points:
                        kp.interpolation = 'CONSTANT'

    # 4. Cleanup Hierarchy: Remove empty containers (keeps Meshes due to parenting)
    for o in new_objs:
        if o.name in bpy.data.objects:
            if o.type == 'EMPTY' or not o.data:
                bpy.data.objects.remove(o, do_unlink=True)

# Finalize
bpy.context.scene.frame_start = 1
bpy.context.scene.frame_end = len(frame_files)
bpy.context.scene.frame_set(1)

print(f"Multi-File Sync finished: {{len(frame_files)}} frames ready.")
"""
    with open(script_path, "w") as f:
        f.write(blender_script)

def generate_blender_script_one(path):
    script_path = os.path.splitext(path)[0] + "_setup.py"
    blender_script = f"""# created with BatchMol {ver_no} (C) 2026 by Dr. Tobias Schulz
# ==============================================================================
# USER GUIDE for BatchMol Blender Animation (One File Mode)
# ==============================================================================
# (A) Run this Script within Blender
#
# 1. GLOBAL VISUAL CONTROL: 
#    This script links all imported meshes to "MASTER" materials in your template.
#    Edit these materials in the 'Material Properties' tab to update ALL frames:
#    - 'MASTER_Molecule'  -> Controls atoms and bonds (mol_***)
#    - 'MASTER_Orb_Pos'   -> Controls positive lobes (orb_pos_***, spin_pos_***)
#    - 'MASTER_Orb_Neg'   -> Controls negative lobes (orb_neg_***, spin_neg_***)
#
# 2. RETAINING COLORS (CPK):
#    'MASTER_Molecule' uses 'Vertex Colors' (Color Attributes).
#    In the Shader Editor, ensure a 'Color Attribute' node is connected to the 
#    'Base Color' and 'Emission Color' of the Principled BSDF.
#
# 3. POSITIONING:
#    Select the 'TRAJECTORY_CONTROL' (Empty) to move, rotate, or scale the 
#    entire animation sequence simultaneously over your scene.
# ==============================================================================

import bpy, re, os

# --- Helper: Natural Sort (mesh_2 comes before mesh_10) ---
def natural_key(text):
    return [int(c) if c.isdigit() else c.lower() for c in re.split('(\\\\d+)', text)]

# 1. Controller Setup
if "TRAJECTORY_CONTROL" not in bpy.data.objects:
    cntrl = bpy.data.objects.new("TRAJECTORY_CONTROL", None)
    bpy.context.collection.objects.link(cntrl)
else:
    cntrl = bpy.data.objects["TRAJECTORY_CONTROL"]

# 2. Discovery and FORCE SORT
container = bpy.data.objects.get("Renderer Node")
if not container:
    all_objs = [o for o in bpy.data.objects if o.type == 'MESH' and "MASTER" not in o.name]
else:
    all_objs = [child for child in container.children if child.type == 'MESH']

# force correct order
all_objs.sort(key=lambda o: natural_key(o.name))

# 3. Processing Slots
slots_per_frame = 4
for i, obj in enumerate(all_objs):
    frame_idx = (i // slots_per_frame) + 1
    slot_idx = i % slots_per_frame 
    
    obj.parent = cntrl
    
    # Material Assignment
    m_names = ["MASTER_Molecule", "MASTER_Orb_Pos", "MASTER_Orb_Neg", "MASTER_Surface"]
    mat = bpy.data.materials.get(m_names[slot_idx])
    if mat:
        obj.data.materials.clear()
        obj.data.materials.append(mat)
        obj.color = mat.diffuse_color

    # Animation
    is_dummy = len(obj.data.polygons) == 0
    obj.scale = (0, 0, 0)
    obj.keyframe_insert(data_path="scale", frame=frame_idx - 1)
    obj.scale = (1, 1, 1) if not is_dummy else (0, 0, 0)
    obj.keyframe_insert(data_path="scale", frame=frame_idx)
    obj.scale = (0, 0, 0)
    obj.keyframe_insert(data_path="scale", frame=frame_idx + 1)

    # --- Constant Interpolation Fix ---
    if obj.animation_data and obj.animation_data.action:
        act = obj.animation_data.action
        if hasattr(act, "fcurves"):
            for fc in act.fcurves:
                for kp in fc.keyframe_points:
                    kp.interpolation = 'CONSTANT'

# 4. Viewport Fix
for area in bpy.context.screen.areas:
    if area.type == 'VIEW_3D':
        for space in area.spaces:
            if space.type == 'VIEW_3D': space.shading.color_type = 'OBJECT'

bpy.context.scene.frame_end = len(all_objs) // slots_per_frame
bpy.context.scene.frame_set(1)
print(f"Sorted {{len(all_objs)}} objects. Timeline ready.")
"""
    with open(script_path, "w") as f:
        f.write(blender_script)

#### Surface Section #####
def generate_blender_script_esp_multi(path):
    script_path = os.path.splitext(path)[0] + "_setup.py"
    current_path = os.getcwd().replace("\\", "/") 
    
    blender_script = f"""# created with BatchMol {ver_no} (C) 2026 by Dr. Tobias Schulz
# ==============================================================================
# USER GUIDE for BatchMol Blender Animation (Multi File Mode)
# ==============================================================================
# Note: before running this script: adapt "Metallic", "Alpha", "Roughness" and
#       "Emission" in Section 3 (B) under "if bsdf..." to your liking
# 
# (A) Run this Script within Blender
#
# 1. GLOBAL VISUAL CONTROL: 
#    This script links all imported meshes to "MASTER" materials in your template.
#    Edit these materials in the 'Material Properties' tab to update ALL frames:
#    - 'MASTER_Molecule'  -> Controls atoms and bonds (mol_***)
#
# 2. RETAINING COLORS (CPK):
#    'MASTER_Molecule' uses 'Vertex Colors' (Color Attributes).
#    In the Shader Editor, ensure a 'Color Attribute' node is connected to the 
#    'Base Color' and 'Emission Color' of the Principled BSDF.
#
# 3. POSITIONING:
#    Select the 'TRAJECTORY_CONTROL' (Empty) to move, rotate, or scale the 
#    entire animation sequence simultaneously over your scene.
#
# 4. SCALEBAR:
#    Must be imported separately! Look for "*_scalebar.glb", position and scale
#    according to your needs
#
# (B) CLEANUP
#    Manual cleanup of empty objects neccessary
#    Search for e.g. 'Camera Node***' in Outliner -> Select all (A) 
#    -> Right Click -> 'Delete Hierarchy'. This removes Cameras but keeps Meshes.
# ==============================================================================

import bpy, os, re

path_to_glb = "{current_path}"
protected = ["Camera", "Plane", "Cylinder", "Sun", "World", "TRAJECTORY_CONTROL", "MASTER", "DUMMY"]

# 1. Controller Setup
if "TRAJECTORY_CONTROL" not in bpy.data.objects:
    cntrl = bpy.data.objects.new("TRAJECTORY_CONTROL", None)
    bpy.context.scene.collection.objects.link(cntrl)
else:
    cntrl = bpy.data.objects["TRAJECTORY_CONTROL"]

# 2. File Discovery
files = sorted([f for f in os.listdir(path_to_glb) if f.endswith(".glb") and "scalebar" not in f])

# 3. Import Loop
for i, filename in enumerate(files):
    filepath = os.path.join(path_to_glb, filename)
    bpy.ops.import_scene.gltf(filepath=filepath)
    
    # Sorting of objects within file (0=Mol, 1=Surf)
    new_objs = [o for o in bpy.context.selected_objects if o.type == 'MESH']
    new_objs.sort(key=lambda o: [int(c) if c.isdigit() else c.lower() for c in re.split('(\\\\d+)', o.name)])
    
    current_frame = i + 1 

    for slot_idx, obj in enumerate(new_objs):
        # --- A) POSITIONING ---
        old_matrix = obj.matrix_world.copy()
        obj.parent = cntrl
        obj.matrix_world = old_matrix

        # --- B) MATERIAL LOGIC (Slot assignment within frames) ---
        if slot_idx == 0:
            # Molecule -> Link to MASTER_Molecule
            mat = bpy.data.materials.get("MASTER_Molecule")
            if mat:
                obj.data.materials.clear()
                obj.data.materials.append(mat)
                obj.color = mat.diffuse_color
                    
        elif slot_idx == 1 and len(obj.data.polygons) > 10:
            # ESP-Surface: Preserve Colors + Refine Properties
            if obj.data.materials:
                esp_mat = obj.data.materials[0]
                esp_mat.use_nodes = True
                esp_mat.blend_method = 'BLEND'
                
                nodes = esp_mat.node_tree.nodes
                links = esp_mat.node_tree.links
                bsdf = nodes.get("Principled BSDF")
                
                if bsdf:
                    bsdf.inputs['Alpha'].default_value = 0.4
                    bsdf.inputs['Metallic'].default_value = 0.3
                    bsdf.inputs['Roughness'].default_value = 0.2
                    
                    # Link Base Color to Emission (Rainbow Glow)
                    if bsdf.inputs['Base Color'].is_linked:
                        source_socket = bsdf.inputs['Base Color'].links[0].from_socket
                        links.new(source_socket, bsdf.inputs['Emission Color'])
                    
                    if 'Emission Strength' in bsdf.inputs:
                        bsdf.inputs['Emission Strength'].default_value = 0.6

        # --- C) ANIMATION ---
        obj.scale = (0, 0, 0)
        obj.keyframe_insert(data_path="scale", frame=current_frame - 1)
        obj.scale = (1, 1, 1) if len(obj.data.vertices) > 1 else (0, 0, 0)
        obj.keyframe_insert(data_path="scale", frame=current_frame)
        obj.scale = (0, 0, 0)
        obj.keyframe_insert(data_path="scale", frame=current_frame + 1)
        
        # Constant Interpolation
        if obj.animation_data and obj.animation_data.action:
            if hasattr(obj.animation_data.action, "fcurves"):
                for fc in obj.animation_data.action.fcurves:
                    for kp in fc.keyframe_points: kp.interpolation = 'CONSTANT'
    
    # Cleanup Junk Nodes (delete only empty nodes)
    for o in bpy.context.selected_objects:
        if o.type != 'MESH':
            bpy.data.objects.remove(o, do_unlink=True)

# 4. Final Scene Sync
bpy.context.scene.frame_start = 1
bpy.context.scene.frame_end = len(files)
bpy.context.scene.frame_set(1)
"""
    with open(script_path, "w") as f:
        f.write(blender_script)

def generate_blender_script_esp_one(path):
    script_path = os.path.splitext(path)[0] + "_setup.py"
    
    blender_script = f"""# created with BatchMol {ver_no} (C) 2026 by Dr. Tobias Schulz
# ==============================================================================
# USER GUIDE for BatchMol Blender Animation (One File Mode)
# ==============================================================================
# Note: before running this script: adapt "Metallic", "Alpha", "Roughness" and
#       "Emission" in Section 3 (B) under "if bsdf..." to your liking
# 
# (A) Run this Script within Blender
#
# 1. GLOBAL VISUAL CONTROL: 
#    This script links all imported meshes to "MASTER" materials in your template.
#    Edit these materials in the 'Material Properties' tab to update ALL frames:
#    - 'MASTER_Molecule'  -> Controls atoms and bonds (mol_***)
#
# 2. RETAINING COLORS (CPK):
#    'MASTER_Molecule' uses 'Vertex Colors' (Color Attributes).
#    In the Shader Editor, ensure a 'Color Attribute' node is connected to the 
#    'Base Color' and 'Emission Color' of the Principled BSDF.
#
# 3. POSITIONING:
#    Select the 'TRAJECTORY_CONTROL' (Empty) to move, rotate, or scale the 
#    entire animation sequence simultaneously over your scene.
#
# 4. SCALEBAR:
#    Must be imported separately! Look for "*_scalebar.glb", position and scale
#    according to your needs
# ==============================================================================

import bpy, re, os

def natural_key(text):
    return [int(c) if c.isdigit() else c.lower() for c in re.split('(\\\\d+)', text)]

# 1. Controller Setup
if "TRAJECTORY_CONTROL" not in bpy.data.objects:
    cntrl = bpy.data.objects.new("TRAJECTORY_CONTROL", None)
    bpy.context.scene.collection.objects.link(cntrl)
else:
    cntrl = bpy.data.objects["TRAJECTORY_CONTROL"]

# 2. Discovery & Sorting
protected = ["Camera", "Plane", "Sun", "World", "TRAJECTORY_CONTROL", "MASTER", "DUMMY", "STATIC_CB"]
container = bpy.data.objects.get("Renderer Node")

if container:
    all_objs = [child for child in container.children if child.type == 'MESH']
else:
    all_objs = [o for o in bpy.data.objects if o.type == 'MESH' and not any(p in o.name for p in protected)]

all_objs.sort(key=lambda o: natural_key(o.name))

# 3. Processing Slots (0=Mol, 1=Surf)
slots_per_frame = 2
for i, obj in enumerate(all_objs):
    frame_idx = (i // slots_per_frame) + 1
    slot_idx = i % slots_per_frame 
    
    obj.parent = cntrl
    
    # --- Material-Logic (Hybrid Pro) ---
    if slot_idx == 0:
        # Molecule -> Link to MASTER_Molecule
        mat = bpy.data.materials.get("MASTER_Molecule")
        if mat:
            obj.data.materials.clear()
            obj.data.materials.append(mat)
            obj.color = mat.diffuse_color
            
    elif slot_idx == 1 and len(obj.data.polygons) > 10:
        # ESP-Surface: Preserve Colors + Refine Properties
        if obj.data.materials:
            esp_mat = obj.data.materials[0]
            esp_mat.use_nodes = True
            esp_mat.blend_method = 'BLEND'  # Enable Transparency
            
            nodes = esp_mat.node_tree.nodes
            links = esp_mat.node_tree.links
            bsdf = nodes.get("Principled BSDF")
            
            if bsdf:
                # Adjust properties (Alpha, Metallic, Roughness)
                bsdf.inputs['Alpha'].default_value = 0.4
                bsdf.inputs['Metallic'].default_value = 0.3
                bsdf.inputs['Roughness'].default_value = 0.2
                
                # Link Base Color to Emission to make the rainbow glow
                if bsdf.inputs['Base Color'].is_linked:
                    source_socket = bsdf.inputs['Base Color'].links[0].from_socket
                    links.new(source_socket, bsdf.inputs['Emission Color'])
                
                if 'Emission Strength' in bsdf.inputs:
                    bsdf.inputs['Emission Strength'].default_value = 0.6

    # 4. Animation (Visibility via Scale)
    is_dummy = len(obj.data.polygons) == 0
    obj.scale = (0, 0, 0)
    obj.keyframe_insert(data_path="scale", frame=frame_idx - 1)
    obj.scale = (1, 1, 1) if not is_dummy else (0, 0, 0)
    obj.keyframe_insert(data_path="scale", frame=frame_idx)
    obj.scale = (0, 0, 0)
    obj.keyframe_insert(data_path="scale", frame=frame_idx + 1)

    # Constant Interpolation
    if obj.animation_data and obj.animation_data.action:
        act = obj.animation_data.action
        if hasattr(act, "fcurves"):
            for fc in act.fcurves:
                for kp in fc.keyframe_points: kp.interpolation = 'CONSTANT'

# 5. Timeline & Viewport
bpy.context.scene.frame_end = len(all_objs) // slots_per_frame
bpy.context.scene.frame_set(1)

for area in bpy.context.screen.areas:
    if area.type == 'VIEW_3D':
        for space in area.spaces:
            if space.type == 'VIEW_3D': space.shading.color_type = 'OBJECT'

print(f"Hybrid ESP Setup complete. Alpha and Emission applied to {{len(all_objs)//4}} frames.")
"""
    with open(script_path, "w") as f:
        f.write(blender_script)

cpk_colors = defaultdict(lambda: "magenta")
cpk_colors.update({
    # --- 0. Dummy / Ghost / Special Atoms ---
    -3: "#DBF568F7", # Gh
    -2: "#B4C287F7", # Da
    -1: "#E9778AF7", # X
     0: "#15FBFBF7", # Bq

    # --- Period 1 ---
     1: "white",       # H
     2: "#D9FFFF",     # He (Helium - light blue/whitish)

    # --- Period 2 ---
     3: "#CC80FF",     # Li (Lithium - violet)
     4: "#C2FF00",     # Be (Beryllium - light green)
     5: "pink",        # B
     6: "gray",        # C
     7: "blue",        # N
     8: "red",         # O
     9: "orange",      # F
    10: "#B3E3F5",     # Ne (Neon - light blue)

    # --- Period 3 ---
    11: "#DEE219B0",   # Na
    12: "darkgreen",   # Mg
    13: "#BFA6A6",     # Al (Aluminium - silver-pink)
    14: "darkgrey",    # Si
    15: "brown",       # P
    16: "yellow",      # S
    17: "green",       # Cl
    18: "#80E1E6",     # Ar (Argon)

    # --- Period 4 (including transition metals) ---
    19: "#8F40D4",     # K (Potassium - violet)
    20: "#3DFF00",     # Ca (Calcium - light green)
    21: "#E6E6E6",     # Sc (Scandium)
    22: "gray",        # Ti (Titanium)
    23: "#A6A6AB",     # V (Vanadium)
    24: "darkcyan",    # Cr
    25: "#9C7AC7",     # Mn (Manganese)
    26: "darkorange",  # Fe
    27: "royalblue",   # Co
    28: "silver",      # Ni
    29: "chocolate",   # Cu
    30: "#7D80B2",     # Zn (Zinc)
    31: "#C28F8F",     # Ga (Gallium)
    32: "#668F8F",     # Ge (Germanium)
    33: "#BD80E3",     # As (Arsenic)
    34: "#FFA100",     # Se (Selenium)
    35: "darkred",     # Br
    36: "#5CB8D1",     # Kr (Krypton)

    # --- Period 5 ---
    37: "#702EB0",     # Rb (Rubidium)
    38: "#00FF00",     # Sr (Strontium)
    39: "#94FFFF",     # Y (Yttrium)
    40: "cadetblue",   # Zr
    41: "#73C2C9",     # Nb (Niobium)
    42: "#54B5B5",     # Mo (Molybdenum)
    43: "#3B9E9E",     # Tc (Technetium)
    44: "teal",        # Ru
    45: "deeppink",    # Rh
    46: "#006985",     # Pd (Palladium)
    47: "#E6E6E6",     # Ag (Silver)
    48: "#FFD98F",     # Cd (Cadmium)
    49: "#A67573",     # In (Indium)
    50: "#668080",     # Sn (Tin)
    51: "#9E51BA",     # Sb (Antimony)
    52: "#D47A00",     # Te (Tellurium)
    53: "darkviolet",  # I
    54: "#429EB0",     # Xe (Xenon)

    # --- Period 6 (including lanthanides & heavy metals) ---
    55: "#57178F",     # Cs (Caesium)
    56: "#00C200",     # Ba (Barium)
    57: "#70D4FF",     # La (Lanthanum)
    58: "#ffffc7",     # Ce (Cerium)
    59: "#d9ffc7",     # Pr (Praseodymium)
    60: "#c7ffc7",     # Nd (Neodymium)
    61: "#c7ffab",     # Pm (Promethium)
    62: "#c7ff8f",     # Sm (Samarium)
    63: "#c7ff66",     # Eu (Europium)
    64: "#c7ff3d",     # Gd (Gadolinium)
    65: "#c7ff17",     # Tb (Terbium)
    66: "#a3ff00",     # Dy (Dysprosium)
    67: "#b3e300",     # Ho (Holmium)
    68: "#00d900",     # Er (Erbium)
    69: "#00b500",     # Tm (Thulium)
    70: "#009c00",     # Yb (Ytterbium)
    71: "#008200",     # Lu (Lutetium)
    72: "#4dc2ff",     # Hf (Hafnium)
    73: "#4da6ff",     # Ta (Tantalum)
    74: "#0B0846CD",   # W
    75: "#2677ff",     # Re (Rhenium)
    76: "#2645ff",     # Os (Osmium)
    77: "#1715d4",     # Ir (Iridium)
    78: "lightgrey",   # Pt
    79: "#ffd123",     # Au (Gold)
    80: "#b8b8d1",     # Hg (Mercury)
    81: "#a6544d",     # Tl (Thallium)
    82: "#575961",     # Pb (Lead)
    83: "#9e4fb5",     # Bi (Bismuth)
    84: "#ab5c00",     # Po (Polonium)
    85: "#754f45",     # At (Astatine)
    86: "#428296",     # Rn (Radon)

    # --- Period 7 (actinides to uranium) ---
    87: "#420066",     # Fr (Francium)
    88: "#007d00",     # Ra (Radium)
    89: "#70abfa",     # Ac (Actinium)
    90: "#00baFF",     # Th (Thorium)
    91: "#00a1ff",     # Pa (Protactinium)
    92: "#008fff"      # U (Uranium)
})

# Bond Parameters (Covalent Radii in Angstroms)
cov_radii = {
    # --- Special / Dummy / Ghost Atoms ---
    -4: 1.00,  # XX
    -3: 1.00,  # Gh (Ghost atom)
    -2: 1.00,  # Da (Dummy atom)
    -1: 1.00,  # X (Extra point/axis)
     0: 0.00,  # Bq (Bucky-quark / Ghost for NICS)

    # --- Period 1 ---
     1: 0.31,  # H (Hydrogen)
     2: 0.28,  # He (Helium)

    # --- Period 2 ---
     3: 1.28,  # Li (Lithium)
     4: 0.96,  # Be (Beryllium)
     5: 0.82,  # B (Boron)
     6: 0.76,  # C (Carbon)
     7: 0.71,  # N (Nitrogen)
     8: 0.66,  # O (Oxygen)
     9: 0.57,  # F (Fluorine)
    10: 0.58,  # Ne (Neon)

    # --- Period 3 ---
    11: 1.66,  # Na (Sodium)
    12: 1.41,  # Mg (Magnesium)
    13: 1.21,  # Al (Aluminium)
    14: 1.11,  # Si (Silicon)
    15: 1.06,  # P (Phosphorus)
    16: 1.05,  # S (Sulfur)
    17: 1.02,  # Cl (Chlorine)
    18: 1.06,  # Ar (Argon)

    # --- Period 4 (including transition metals) ---
    19: 2.03,  # K (Potassium)
    20: 1.76,  # Ca (Calcium)
    21: 1.70,  # Sc (Scandium)
    22: 1.60,  # Ti (Titanium)
    23: 1.53,  # V (Vanadium)
    24: 1.39,  # Cr (Chromium)
    25: 1.39,  # Mn (Manganese)
    26: 1.32,  # Fe (Iron)
    27: 1.26,  # Co (Cobalt)
    28: 1.21,  # Ni (Nickel)
    29: 1.32,  # Cu (Copper)
    30: 1.22,  # Zn (Zinc)
    31: 1.22,  # Ga (Gallium)
    32: 1.20,  # Ge (Germanium)
    33: 1.19,  # As (Arsenic)
    34: 1.20,  # Se (Selenium)
    35: 1.20,  # Br (Bromine)
    36: 1.16,  # Kr (Krypton)

    # --- Period 5 ---
    37: 2.20,  # Rb (Rubidium)
    38: 1.95,  # Sr (Strontium)
    39: 1.90,  # Y (Yttrium)
    40: 1.48,  # Zr (Zirconium)
    41: 1.47,  # Nb (Niobium)
    42: 1.46,  # Mo (Molybdenum)
    43: 1.43,  # Tc (Technetium)
    44: 1.26,  # Ru (Ruthenium)
    45: 1.35,  # Rh (Rhodium)
    46: 1.39,  # Pd (Palladium)
    47: 1.45,  # Ag (Silver)
    48: 1.44,  # Cd (Cadmium)
    49: 1.42,  # In (Indium)
    50: 1.39,  # Sn (Tin)
    51: 1.39,  # Sb (Antimony)
    52: 1.38,  # Te (Tellurium)
    53: 1.39,  # I (Iodine)
    54: 1.40,  # Xe (Xenon)

    # --- Period 6 (including lanthanides & heavy metals) ---
    55: 2.44,  # Cs (Caesium)
    56: 2.15,  # Ba (Barium)
    57: 2.07,  # La (Lanthanum)
    58: 2.04,  # Ce (Cerium)
    59: 2.03,  # Pr (Praseodymium)
    60: 2.01,  # Nd (Neodymium)
    61: 1.99,  # Pm (Promethium)
    62: 1.98,  # Sm (Samarium)
    63: 1.98,  # Eu (Europium)
    64: 1.96,  # Gd (Gadolinium)
    65: 1.94,  # Tb (Terbium)
    66: 1.92,  # Dy (Dysprosium)
    67: 1.92,  # Ho (Holmium)
    68: 1.89,  # Er (Erbium)
    69: 1.90,  # Tm (Thulium)
    70: 1.87,  # Yb (Ytterbium)
    71: 1.87,  # Lu (Lutetium)
    72: 1.75,  # Hf (Hafnium)
    73: 1.70,  # Ta (Tantalum)
    74: 1.62,  # W (Tungsten)
    75: 1.51,  # Re (Rhenium)
    76: 1.44,  # Os (Osmium)
    77: 1.41,  # Ir (Iridium)
    78: 1.28,  # Pt (Platinum)
    79: 1.36,  # Au (Gold)
    80: 1.32,  # Hg (Mercury)
    81: 1.45,  # Tl (Thallium)
    82: 1.46,  # Pb (Lead)
    83: 1.48,  # Bi (Bismuth)
    84: 1.40,  # Po (Polonium)
    85: 1.50,  # At (Astatine)
    86: 1.50,  # Rn (Radon)

    # --- Period 7 (actinides to uranium) ---
    87: 2.60,  # Fr (Francium)
    88: 2.21,  # Ra (Radium)
    89: 2.15,  # Ac (Actinium)
    90: 2.06,  # Th (Thorium)
    91: 2.00,  # Pa (Protactinium)
    92: 1.96   # U (Uranium)
}
# Standard Radius for unknown elements
default_radius = 1.0

# current Version !!!!
ver_no = "4.5"
# new: (4.4)
# - corrected ESP and Spin Density
# - adaptive parallelized mode for ESP calculation
# - stabilized color dictionary
# - povray: adaptive bond threshold
# - improved parallelization, requires parallel PySCF
# - improved iso density calculation
# - Scalebar for Blender export
# - non-symmetric ScaleBar
# new: (4.5)
# - complete list of cpk colors and cov_radii for all elements
# - correction in povray export (atom colors, header section)
# - correction cpk.color Dictionary in blender export
# - NICS workflow
# - bdf pipelline
# - input file (params.txt) as alternative


@click.command(context_settings=dict(ignore_unknown_options=True))
@click.argument('files', nargs=-1) # Can hold scan.*.xyz, scan.*.molden, or orca.log
@click.option('--type', '-p', default='esp',
              help='Execution mode: "mo", "esp", "spin", "spin-m", '
                   '"nics-inp" (Generate NICS cluster inputs), "nics-out" (Parse & Plot NICS field tensors), '
                   '"xyz2molden" (Aligns and converts trajectory to molden series). Default: "esp".')
@click.option('--o_file', '-o', default='output',
              help='Output base name, default "output" (will append .inc/.glb/.sh/.py/.xyz).')
@click.option('--obj_name', '-n', default='molecule',
              help='Object name prefix inside the generated output, default "molecule".')
@click.option('--iso_level', '-l', type=float,
              help='Isosurface level. Default: 0.02 for orbitals, 0.002 for scalar fields.')
@click.option('--n_pts', nargs=3, type=int, default=(50, 50, 50),
              help='Number of grid points (3D density mesh), default 50 50 50.')
@click.option('--padding', type=float, default=4.0,
              help='Padding around the molecule for grid calculation in Angstrom, default 4.0.')
@click.option('--cmap', '-c', default='rainbow',
              help='Colormap for color-mapped scalar fields, default "rainbow".')
@click.option('--orb_index', '-i', type=int, default=0,
              help='Orbital index for MO plotting, default 0.')
@click.option('--spin', '-s', type=int, default=0,
              help='Electron spin selection: 0 = Alpha (default), 1 = Beta.')
@click.option('--v_max', '-v', default=None, type=str,
              help='Limits for the scalebar. One value sets a symmetric scale (-X to +X). '
                   'Two values set custom limits (min max, e.g., -v "-5 15").')
@click.option('--o_mode', '-M', default="pov",
              help='Output engine mode: "pov" -> POV-Ray .inc (default), "bld" -> Blender Multi .glb, "bld-one" -> Blender OneFile.')
# =====================================================================
# NEW EXTENDED OPTIONS FOR NICS PIPELINES & GEOMETRY CONVERSIONS
# =====================================================================
@click.option('--nics_grid', '-g', default=None,
              help='Spatial distribution for Bq dummy atoms: '
                   '"ellipsoid" (Inertial ellipsoid), "plane" (3-atom index defined plane), '
                   '"radial" (radial point distribution on plane, 3-atom index defined plane). '
                   '"iso" (Mapped directly onto a density isosurface - requires MOLDEN/FCHK input). '
                   '"bq_zmat" (Single Bq Points with 3 reference Atoms and constant relative position ' \
                   'throughout the IRC Traj. Set reference using "zmat_pts")')  
@click.option('--zmat_pts', default=None,
              help= 'Define Single Bq Points with 3 reference Atoms and respective distance, bond angle ' \
                    'and dihedral. ' \
                    'e.g. [[0, 1, 2, dist, angle, dihedral], [...], ...]. ' \
                    'Only active for grid mode (--nics_grid) "bq_zmat"'
              )
@click.option('--nics_atoms', nargs=3, type=int, default=(0, 1, 2),
               help='The three 0-based atom indices defining the plane if --nics_grid="plane" or "radial".' \
                    ' e.g. --nics_atoms 0 1 2. ')
@click.option('--nics_pts', default="10 10",
              help='Grid density for Bq placement. Enter two numbers for "plane"/"radial" (e.g. "10 10"). '
                   'Enter a single number for "ellipsoid"/"iso" (e.g. "150").')
@click.option('--nics_type', '-t', default='iso',
              help='Visualization type for NICS evaluation: '
                   '"zz" (Renders independent NICS_zz isosurfaces), '
                   '"iso" (Renders color-mapped property isosurfaces, default), '
                   '"ellipsoid" (Renders 3D shielding tensor ellipsoids colored by directional eigenvalues). '
                   '"dumbbell" (Uses dumbbells as 3D shielding tensor representation colored by directional eigenvalues).')
@click.option('--scale', type=float, default=0.8,
              help='NICS tensor scaling factor for ellipsoid/dumbbell representations (default: 0.8)')
@click.option('--bq_sym', default=None,
              help='User-defined dummy atom label. If omitted, smart defaults based on --qc_target are applied.')
@click.option('--qc_target', default='orca',
              help='Target quantum chemistry package for input generation: "orca", "nwchem", "pyscf". Default: "orca".')
@click.option('--bdf/--no-bdf', default=None,
              help='Save extracted surfaces/tensors as a compact .bdf binary '
                   '(enabled by default for nics-out, disabled for all other modes).')
@click.option('--bdf_only', is_flag=True, default=False,
              help='Only compile the compact .bdf binary without rendering POV-Ray or Blender files. '
                   '(--bdf is enabled automatically)')

def main(files, o_file, obj_name, iso_level, n_pts, padding, type, cmap, orb_index, spin, v_max, o_mode,
         nics_grid, nics_atoms, nics_pts, nics_type, bq_sym, qc_target, zmat_pts, scale, bdf, bdf_only):
    # ---------------------------------------------------------------------
    # PRE-FLIGHT INITIALIZATION & PARAMETER INTEGRITY CHECKS
    # ---------------------------------------------------------------------
    if not files:
        msg="❌ Error: No input files specified. Please provide coordinates or log files."
        click.echo(msg, err=True)
        sys.exit(1)

    for f_path in files:
        if not os.path.exists(f_path):
            click.echo(f"❌ Error: Input file '{f_path}' not found!", err=True)
            sys.exit(1)

    execution_type = type.lower().strip()
    output_mode = o_mode.lower().strip()
    ntype = nics_type.lower().strip()
    
    # Validate execution and output engine modes
    valid_types = {'mo', 'esp', 'spin', 'spin-m', 'nics-inp', 'nics-out', 'xyz2molden'}
    valid_modes = {'pov', 'bld', 'bld-one'}

    if execution_type not in valid_types:
        click.echo(f"❌ Error: Invalid execution mode '--type {type}'. Choose from {list(valid_types)}.", err=True)
        return
    if output_mode not in valid_modes:
        click.echo(f"❌ Error: Invalid output mode '--o_mode {o_mode}'. Choose from {list(valid_modes)}.", err=True)
        return

    if execution_type == "nics-out" and ntype not in {"zz", "iso", "ellipsoid", "dumbbell"}:
        click.echo(f"❌ Error: Invalid --nics_type '{nics_type}'. Choose 'zz', 'iso', 'ellipsoid' or 'dumbbell'.", err=True)
        return

    if output_mode in {'bld', 'bld-one'}:
        click.echo(f"⏳ Trying to start Xvfb on Linux for headless 3D rendering. This may take a moment...")
        ensure_headless_display()

    # =====================================================================
    # MASTER PARAMETER VALIDATION ENGINE (OrbVista / BatchMol Core Gate)
    # =====================================================================
    ctx = click.get_current_context()

    # --- 1. RESOLVE SCALEBAR LIMITS (v_min_val, v_max_val) ---
    v_min_val, v_max_val = None, None
    color_mapped_modes = {"esp", "spin-m", "nics-out"}

    if execution_type in color_mapped_modes:
        if cmap not in colormaps:
            click.echo(f"⚠️ Warning: Entered Colormap '{cmap}' not a valid Matplotlib Colormap, Switching to default 'rainbow'")
            cmap = 'rainbow'

        if ctx.get_parameter_source('cmap') == click.core.ParameterSource.DEFAULT:
            click.echo(f"ℹ️ Notice: Using default Colormap: '{cmap}'")

        if v_max is None:
            # Fallback to smart defaults
            if execution_type == "spin-m": v_min_val, v_max_val = -1.0, 1.0
            elif execution_type == "esp": v_min_val, v_max_val = -0.15, 0.15
            elif execution_type == "nics-out": v_min_val, v_max_val = -15.0, 15.0
            click.echo(f"ℹ️ Notice: Using default symmetric color limits: {v_min_val} to {v_max_val}")
        else:
            # FIX 1: Tokenize the flexible v_max string input
            tokens = v_max.strip().split()
            try:
                v_limits = [float(t) for t in tokens]
            except ValueError:
                click.echo("❌ Error: Color limits (-v / --v_max) must contain valid numbers!", err=True)
                return

            if len(v_limits) == 1:
                v_max_val = abs(v_limits[0])
                v_min_val = -v_max_val
                click.echo(f"ℹ️ Notice: Single color limit provided. Symmetrizing: {v_min_val} to {v_max_val}")
            elif len(v_limits) >= 2:
                v_min_val = v_limits[0]
                v_max_val = v_limits[1]
                click.echo(f"ℹ️ Notice: Custom asymmetric color limits activated: {v_min_val} to {v_max_val}")
            else:
                v_min_val, v_max_val = -15.0, 15.0

        # FIX: Use completely unique variable names to prevent overlapping with the click parameter 'v_max'
        v_min_final = v_min_val
        v_max_final = v_max_val
        if v_min_final > v_max_final:
            click.echo(f"⚠️ Warning: v_min ({v_min_final}) > v_max ({v_max_final}). Swapping bounds automatically.")
            v_min_final, v_max_final = v_max_final, v_min_final
        elif np.isclose(v_min_final, v_max_final):
            v_max_final = v_min_final + 1e-4
            click.echo(f"⚠️ Warning: v_min equals v_max ({v_min_final}). Adjusted v_max to {v_max_final} to prevent zero-range colormap.")

    if bdf is None: # no explicit user setting
        # enables bdf writing by default for 'nics-out'
        write_bdf_flag = (execution_type == 'nics-out')
    else:
        write_bdf_flag = bdf

    if bdf_only:
        write_bdf_flag = True
        if ctx.get_parameter_source('o_mode') != click.core.ParameterSource.DEFAULT:
            click.echo(f"ℹ️ Notice: '--bdf_only' is active; ignoring output mode '{o_mode}'.")

    # input file extension ('.bdf', '.log', '.molden', etc.)
    ext = os.path.splitext(files[0])[1].lower()
    is_bdf_input = (ext == '.bdf')

    # --- 2. RESOLVE ISO-SURFACE BOUNDARIES (iso_level) ---
    final_iso = None
    active_iso_modes = {"esp", "mo", "spin", "spin-m"}
    is_active_nics_iso = (execution_type == "nics-inp" and nics_grid.lower().strip() == "iso")

    if not is_bdf_input and (execution_type in active_iso_modes or is_active_nics_iso):
        if iso_level is None:
            if execution_type in ["esp", "spin-m"] or is_active_nics_iso:
                final_iso = 0.002
            else:
                final_iso = 0.02
            click.echo(f"ℹ️ Notice: No iso_level provided. Switching to dynamic default: {final_iso}")
        else:
            final_iso = iso_level
    else:
        if ctx.get_parameter_source('iso_level') != click.core.ParameterSource.DEFAULT:
            reason = "pre-compiled .bdf meshes are used" if is_bdf_input else f"mode '{execution_type}'"
            click.echo(f"⚠️ Warning: '--iso_level' is completely ignored because {reason}.")

    iso_level = final_iso

    # --- 3. RESOLVE SPATIAL GRID MESH DEFINITIONS (n_pts, padding) ---
    nx, ny, nz = None, None, None
    final_padding = None
    skip_grid_modes = {"xyz2molden", "nics-out"}

    if execution_type == "nics-inp" and nics_grid.lower().strip() not in ["iso"]:
        skip_grid_modes.add("nics-inp")

    if not is_bdf_input and execution_type not in skip_grid_modes:
        nx, ny, nz = n_pts
        final_padding = padding
        if ctx.get_parameter_source('n_pts') == click.core.ParameterSource.DEFAULT:
            click.echo(f"ℹ️ Notice: No grid resolution (--n_pts) provided. Switching to default: {nx} {ny} {nz}")
        if ctx.get_parameter_source('padding') == click.core.ParameterSource.DEFAULT:
            click.echo(f"ℹ️ Notice: No grid padding (--padding) provided. Switching to default: {final_padding} Å")
    else:
        user_typed_3d_grid = (ctx.get_parameter_source('n_pts') != click.core.ParameterSource.DEFAULT)
        user_typed_padding = (ctx.get_parameter_source('padding') != click.core.ParameterSource.DEFAULT)
        is_padding_needed = (not is_bdf_input and execution_type == "nics-inp" and nics_grid.lower().strip() in ['radial', 'ellipsoid'])

        if user_typed_3d_grid:
            msg = "pre-compiled .bdf data is used." if is_bdf_input else f"mode '{execution_type}'. Use '--nics_pts' instead."
            click.echo(f"⚠️ Warning: 3D Grid density (--n_pts) is completely ignored because {msg}")

        if user_typed_padding and not is_padding_needed:
            msg = "pre-compiled .bdf data is used." if is_bdf_input else f"mode '{execution_type}' with grid topology '{nics_grid}'."
            click.echo(f"⚠️ Warning: Padding options (--padding) are completely ignored because {msg}")

    # FIX 2: Enforce explicit grid selection for raw log parsing runs under 'nics-out'
    if execution_type == "nics-out" and ext in ['.out', '.log'] and nics_grid is None:
        click.echo("❌ Integrity Error: Direct text log parsing (--type nics-out) mandatorily requires "
                    "the specification of the underlying grid topology via '--nics_grid' / '-g'!", err=True)
        return
    # safeguard:
    if ext == '.bdf':
        write_bdf_flag = False

    # Set up normal procedural defaults for input generations if omitted by user
    if execution_type == "nics-inp" and nics_grid is None:
        nics_grid = "plane"  # Standard safe fallback for generation
        click.echo(f"ℹ️ Notice: No nics_grid specified for generation. Falling back to: '{nics_grid}'")

    grid_style = nics_grid.lower().strip() if nics_grid is not None else "none"

    # --- 3.5 SPECIAL NICS PADDING INJECTION ---
    # FIX Part B: Explicitly isolate this message block to 'radial' and 'ellipsoid'. 
    # For 'plane', it remains completely silent and uses the internal baseline value.
    if execution_type == "nics-inp" and nics_grid.lower().strip() in ['radial', 'ellipsoid']:
        final_padding = padding
        if ctx.get_parameter_source('padding') == click.core.ParameterSource.DEFAULT:
            click.echo(f"ℹ️ Notice: No grid padding (--padding) provided. Switching to default: {final_padding} Å")
    else:
        # Fallback without printing any messages for 'plane' or non-grid modes
        final_padding = padding
            
    padding = final_padding

    # --- 4. WAVEFUNCTION PHASE COLORS ---
    rgb_pos, rgb_neg = None, None
    if execution_type in {"mo", "spin"}:
        color_pos = "#F60505F3"
        color_neg = "#5207F3F3"
        rgb_pos = pv.Color(color_pos).float_rgb
        rgb_neg = pv.Color(color_neg).float_rgb

    # --- 5. RESOLVE NICS ATOM INDICES & MESH DENSITY (nics_atoms, nics_pts) ---
    final_nics_atoms = None
    final_nx, final_ny = None, None
    final_total_pts = None
    if nics_grid is not None:
        grid_style = nics_grid.lower().strip()
    else:
        grid_style = "none"

    if execution_type == "nics-inp":
        if grid_style in {"plane", "radial"}:
            final_nics_atoms = [int(idx) for idx in nics_atoms]
            if any(i < 0 for i in final_nics_atoms):
                click.echo("❌ Integrity Error: Atom indices must be 0-based and greater than or equal to 0!", err=True)
                return
        else:
            if ctx.get_parameter_source('nics_atoms') != click.core.ParameterSource.DEFAULT:
                click.echo(f"⚠️ Warning: '--nics_atoms' is completely ignored for grid mode '{nics_grid}'.")

        if bdf is not None:
            click.echo(f"ℹ️ Notice: BDF Setting is ignored during NICS Input preparation")

        ign_params = {
            'bdf_only', 'nics_type', 'o_mode',
            'spin', 'orb_index', 'cmap', 'v_max', 'obj_name', 'scale'
        }
        for param in sorted(ign_params):
            if ctx.get_parameter_source(param) != click.core.ParameterSource.DEFAULT:
                click.echo(f"ℹ️ Notice: Setting '--{param}' is ignored during NICS input generation.")

        # FIX: String-token implementation parsing the updated flexible --nics_pts CLI option
        tokens = nics_pts.strip().split()
        try:
            pt_values = [int(t) for t in tokens]
        except ValueError:
            click.echo("❌ Error: '--nics_pts' must contain valid integer numbers!", err=True)
            return

        if grid_style in {"plane", "radial"}:
            if len(pt_values) >= 2:
                pt_x, pt_y = pt_values[0], pt_values[1]
            elif len(pt_values) == 1:
                pt_x, pt_y = pt_values[0], pt_values[0]
                click.echo(f"ℹ️ Notice: Only one value provided for 2D grid. Symmetrizing to {pt_x}x{pt_y} points.")
            else:
                pt_x, pt_y = 10, 10

            if pt_x <= 0 or pt_y <= 0:
                final_nx, final_ny = 10, 10
                click.echo(f"ℹ️ Notice: Invalid grid density. Switching to default: {final_nx}x{final_ny} points.")
            else:
                final_nx, final_ny = pt_x, pt_y
                
            if ctx.get_parameter_source('nics_pts') == click.core.ParameterSource.DEFAULT:
                click.echo(f"ℹ️ Notice: No nics_pts provided. Using default topology: {final_nx}x{final_ny} points.")
                
        elif grid_style in {"ellipsoid", "iso"}:
            if len(pt_values) >= 1:
                pt_x = pt_values[0]
                if len(pt_values) > 1:
                    click.echo(f"⚠️ Warning: Second parameter of '--nics_pts' ({pt_values[1]}) is ignored for grid mode '{nics_grid}'.")
            else:
                pt_x = 100

            if pt_x <= 0:
                final_total_pts = 100
                click.echo(f"ℹ️ Notice: Invalid total points. Switching to default surface density: {final_total_pts} points.")
            else:
                final_total_pts = pt_x
                
            if ctx.get_parameter_source('nics_pts') == click.core.ParameterSource.DEFAULT:
                click.echo(f"ℹ️ Notice: No total surface points provided. Switching to default density: {final_total_pts} points.")
        
        elif grid_style == 'bq_zmat':
            if ctx.get_parameter_source('nics_pts') != click.core.ParameterSource.DEFAULT:
                click.echo("⚠️ Warning: '--nics_pts' is ignored for grid mode 'bq_zmat'.")

            if not zmat_pts:
                raise click.UsageError("❌ Option '--nics_grid bq_zmat' requires '--zmat_pts' to be set.")
            try:
                clean_str = zmat_pts.strip().strip('"').strip("'")
                parsed_zmat_pts = ast.literal_eval(clean_str)
                
                if not isinstance(parsed_zmat_pts, list) or len(parsed_zmat_pts) == 0:
                    raise ValueError("zmat_pts must be a non-empty list.")
                
                for entry in parsed_zmat_pts:
                    if not isinstance(entry, (list, tuple)) or len(entry) != 6:
                        raise ValueError(f"Invalid Z-Matrix entry (expected 6 values): {entry}")
                    
                    # Check 0-based integer reference indices
                    if any(not isinstance(idx, int) or idx < 0 for idx in entry[:3]):
                        raise ValueError(f"Reference atom indices must be 0-based integers >= 0: {entry[:3]}")
                    
                    # Check numeric internal coordinates and positive bond length r
                    if any(not isinstance(val, (int, float)) for val in entry[3:]):
                        raise ValueError(f"Internal coordinates (r, theta, phi) must be numeric: {entry[3:]}")
                    if entry[3] <= 0:
                        raise ValueError(f"Distance 'r' must be greater than 0: {entry}")
                        
            except Exception as e:
                raise click.UsageError(f"❌ Failed to parse '--zmat_pts': {e}")
    
    elif execution_type == 'nics-out':  
        t_style = nics_type.lower() if nics_type else None
        g_style = grid_style.lower() if grid_style else None

        # 1. bq_zmat only permits Tensor Rep. in output-mode
        if g_style == 'bq_zmat' and t_style not in {'ellipsoid', 'dumbbell'}:
            raise click.UsageError(
                f"❌ Invalid combination: '--nics_grid bq_zmat' requires '--nics_type ellipsoid' or 'dumbbell' (got '{nics_type}')."
            )
        
        # 2. Tensor Plots require bq_zmat-Grid
        if g_style != 'bq_zmat' and t_style in {'ellipsoid', 'dumbbell'}:
            raise click.UsageError(
                f"❌ Invalid combination: '--nics_type {nics_type}' requires '--nics_grid bq_zmat' (got '{grid_style}')."
            )

        # 3. Check Scale parameter (>0), is only used for Tensor Plots
        if g_style != 'bq_zmat' and ctx.get_parameter_source('scale') != click.core.ParameterSource.DEFAULT:
            click.echo(f"⚠️ Warning: '--scale' is completely ignored for grid mode '{grid_style}'.")
        
        if g_style == 'bq_zmat':
            if scale <= 0:
                raise click.UsageError(f"❌ Invalid '--scale' value ({scale}): Scaling factor must be greater than 0.")
            if ctx.get_parameter_source('scale') == click.core.ParameterSource.DEFAULT:
                click.echo(f"ℹ️ Notice: Using default scaling ({scale}) for NICS Tensor Representations.")

    else:
        if ctx.get_parameter_source('nics_atoms') != click.core.ParameterSource.DEFAULT or \
           ctx.get_parameter_source('nics_pts') != click.core.ParameterSource.DEFAULT:
            click.echo(f"⚠️ Warning: NICS-specific options (--nics_atoms / --nics_pts) are completely ignored for mode '{execution_type}'.")

    # --- 6. QC TARGET-DEPENDENT GHOST SYMBOLS (bq_sym & NWChem standard override) ---
    final_bq_sym = bq_sym
    target_engine = qc_target.lower().strip()

    if target_engine not in {'orca', 'nwchem', 'pyscf'}:
        click.echo("❌ Integrity Error: Invalid QC Target, chose from 'orca', 'nwchem' or 'pyscf'")
        return

    if ext == '.bdf':
        if ctx.get_parameter_source('qc_target') != click.core.ParameterSource.DEFAULT:
            click.echo(f"ℹ️ Notice: NICS-specific option (--nics_grid) is completely ignored with *.bdf input'.")
        if nics_grid is not None:
            click.echo(f"ℹ️ Notice: NICS-specific option (--qc_target: '{qc_target}') is completely ignored with *.bdf input'.")
        
    if execution_type == "nics-inp":
        if bq_sym is None:
            if target_engine == 'orca': final_bq_sym = "He:"
            elif target_engine == 'nwchem': final_bq_sym = "bqH" 
            elif target_engine == 'pyscf': final_bq_sym = "GHOST:He"
            click.echo(f"ℹ️ Notice: Automated Bq assignment activated for [{target_engine.upper()}]. Using: '{final_bq_sym}'")
        else:
            final_bq_sym = bq_sym
            click.echo(f"ℹ️ Notice: Custom Bq dummy symbol forced by user: '{final_bq_sym}'")
    elif execution_type == "nics-out" and ext != '.bdf':
        if bq_sym is None:
            if target_engine == 'orca': final_bq_sym = "He"
            elif target_engine == 'nwchem': final_bq_sym = "bq" 
            elif target_engine == 'pyscf': final_bq_sym = "GHOST:He"
            click.echo(f"ℹ️ Notice: Automated Bq assignment activated for [{target_engine.upper()}]. Using: '{final_bq_sym}'")
        else:
            # If the user targets NWChem, override their choice to protect the output parser integrity
            if target_engine == 'nwchem' and bq_sym.lower() != 'bq':
                final_bq_sym = "bq"
                click.echo("⚠️ Warning: NWChem internally reduces all ghost labels to 'bq'. Forcing 'bq' as dummy symbol.")
            else:
                final_bq_sym = bq_sym
                click.echo(f"ℹ️ Notice: Custom Bq dummy symbol forced by user: '{final_bq_sym}'")
    else:
        final_bq_sym = "Bq"

    bq_sym = final_bq_sym

    # Standard Parameter:
    trans=0.6
    i_files=files
    length=len(i_files)

    # Check first file extension to guide the internal pipeline heuristics
    first_file = files[0]
    ext = os.path.splitext(first_file)[1].lower()

    # =====================================================================
    # BRANCH 1: NICS INPUT GENERATION PIPELINE ('nics-inp')
    # =====================================================================
    if execution_type == 'nics-inp':
        click.echo(f"⚙️ OrbVista Pipeline: Generating NICS cluster inputs for target [{qc_target.upper()}]...")
        click.echo(f"📐 Selected Bq distribution topology: '{nics_grid}'")
        
        # Extract lower-case grid style for robust string comparison
        grid_style = nics_grid.lower().strip()
        geometric_grids = {'plane', 'radial', 'ellipsoid'}
        
        # --- NEW PRAXIS GUARDS: TRAJECTORY FILE INTEGRITY CHECKS ---
        if grid_style in geometric_grids:
            valid_xyz_extensions = {'.xyz', '.bxyz', '.fxyz'}
            if ext not in valid_xyz_extensions:
                click.echo(f"❌ Integrity Error: Bq placement via '{nics_grid}' requires a single coordinate trajectory file (.xyz, .bxyz, .fxyz)!", err=True)
                return
            
            # FIX: Use len(files) to check the number of passed file paths in the click argument tuple
            if len(files) > 1:
                click.echo("❌ Integrity Error: This option can only process ONE combined trajectory file!\n"
                           "   👉 Please use MolAlign or the shell command 'cat' to merge your individual xyz steps first.", err=True)
                return

        # Guard Check for wavefunctions (Isosurface grid)
        if grid_style == 'iso' and ext not in ['.molden', '.fchk']:
            click.echo("❌ Integrity Error: Isosurface-based Bq placement (-g iso) requires MOLDEN or FCHK wavefunction files to pre-compute the electronic density!", err=True)
            return

        split_funcs = {
            'orca': create_template_orca,
            'nwchem': create_template_nwchem,
            'pyscf': create_template_pyscf
        }
        if qc_target not in split_funcs:
            click.echo("❌ Integrity Error: Invalid QC Target, chose from 'orca', 'nwchem' or 'pyscf'")
            return
    
        if nics_grid in ['plane', 'radial', 'ellipsoid', 'bq_zmat']:
            # collect input geometries and add Bq Points
            data = MoleculeData.from_xyz(files[0])
            
            # add Bq points to each geometry
            for i in range(len(data.atom_points)):
                if nics_grid in ['plane', 'radial']:
                    bq_coords = gen_bq_coords(data.atom_points[i], final_nics_atoms, 
                                              final_nx, final_ny, padding, nics_grid)
                elif nics_grid == 'ellipsoid':
                    bq_coords = draw_nics_shell_geometry(data.atom_points[i], 
                                        N=final_total_pts, padding=padding) 
                elif nics_grid == 'bq_zmat':
                    bq_coords = gen_bq_from_zmat(data.atom_points[i], data.atom_types[i], parsed_zmat_pts)
                
                num_bq = len(bq_coords)
                at_num = SYMBOL_TO_Z.get('Bq', 0) # standard 'Bq' is used internally
                data.atom_points[i] = np.vstack([data.atom_points[i], bq_coords])
                data.atom_types[i] = np.append(data.atom_types[i], [at_num] * num_bq)
                
        # =====================================================================
        # PATHWAY B: QUANTUM CHEMICAL ELECTRON DENSITY SURFACES ('iso')
        # =====================================================================
        elif nics_grid == 'iso':
            # Initialize empty lists to dynamically stack coordinates frame-by-frame
            all_atom_points = []
            all_atom_types = []
            
            p_bar = tqdm(files, file=sys.stdout)
            for i, name in enumerate(p_bar, start=1): 
                p_bar.set_description(f"Processing {os.path.basename(name)}")
                
                ext = name.split('.')[-1].lower().strip()
                if ext == 'molden':
                    new_data = MoleculeData.from_molden(name)
                elif ext == 'fchk':
                    new_data = MoleculeData.from_fchk(name)
                else:
                    click.echo(f"⚠️ Warning: Skipping unknown file format type '{ext}' for file {name}")
                    continue
                
                # Compute real quantum chemical electron density mesh surface
                surf, _, _ = get_density_molden(new_data, iso_val=iso_level, nx=nx, ny=ny, nz=nz, padding=padding)
                
                # Dynamic ray tracing on the active isosurface framework
                bq_coords = generate_iso_surface_nics_points(surf, final_total_pts)
                num_bq = len(bq_coords)
                at_num = SYMBOL_TO_Z.get('Bq', 0)
                
                # Combine original chemical structure with the projected ghost array
                combined_pts = np.vstack([new_data.atom_points, bq_coords])
                combined_types = np.append(new_data.atom_types, [at_num] * num_bq)
                
                # Append into the master stack trackers
                all_atom_points.append(combined_pts)
                all_atom_types.append(combined_types)
            
            # Package the compiled trajectory safely into a single unified MoleculeData instance
            # to feed the down-stream export pipelines flawlessly.
            data = MoleculeData(
                name=f"{o_file}_iso_blueprint",
                atom_points=all_atom_points,
                atom_types=all_atom_types
            )

        # Export the combined blueprint trajectory mapping file '{o_file}.xyz'
        export_xyz(data, f"{o_file}.xyz", bq_sym)

        # Create target computational cluster configuration template script
        if qc_target in split_funcs: 
            try:
                script_name = split_funcs[qc_target](f"{o_file}.xyz", ver_no,mode='nics', bq_sym=bq_sym)
                msg = f"✅ Batch template successfully compiled: {os.path.basename(script_name)}"
                click.echo(msg)
            except Exception as e:
                msg = f"❌ Failed to write script infrastructure: {str(e)}"
                click.echo(msg, err=True)
        return

    # =====================================================================
    # BRANCH 2: NICS OUTPUT VISUALIZATION PIPELINE ('nics-out')
    # =====================================================================
    elif execution_type == 'nics-out':
        click.echo("🧲 OrbVista Pipeline: Initializing NICS Field Tensor mapping...")

        data = None

        # Binary Compaction Check: If a pre-parsed *.bdf file is provided, load it instantly!
        if ext == '.bdf':
            click.echo(f"⚡ Fast-loading compressed binary trajectory dataset: '{first_file}'")
            try:
                # Load the full archived object from disk
                data = BatchMolData.load_bdf(first_file)
                
                # FIX: Read the stored grid topology from the file metadata to drive the renderer
                stored_grid = getattr(data, 'grid_topology', 'plane')
                click.echo(f"✅ Binary data ingested successfully. Total steps: {len(data.atom_points)} | Locked Grid Topology: '{stored_grid}'")
                
                # Override the CLI nics_grid parameter with the true, hardware-baked format from the file
                nics_grid = stored_grid
            except Exception as e:
                click.echo(f"❌ Critical Error loading binary file: {str(e)}", err=True)
                return
            
        elif ext in ['.out', '.log']:
            click.echo("📂 Initial run: Batch-parsing massive quantum chemistry text logs...")
            # 1. Gather all logs from 'files' array
            # 2. Extract geometries and shielding tensors via parse_orca_nics
            all_names = []
            all_atom_points = []
            all_atom_types = []
            all_tensor_list = []
            all_nics_iso = []
            p_bar = tqdm(files, file=sys.stdout, dynamic_ncols=True)
            for i, name in enumerate(p_bar, start=1): 
                p_bar.set_description(f"Processing {os.path.basename(name)}")

                new_data = MoleculeData.from_log(name, bq_sym)
                if hasattr(new_data, 'error') and new_data.error:
                    tqdm.write(f"⚠️ Warning: Skipping invalid frame log file {os.path.basename(name)}: {new_data.error}")
                    continue

                all_names.append(new_data.name)
                all_atom_points.append(new_data.atom_points)
                all_atom_types.append(new_data.atom_types)
                all_tensor_list.append(new_data.tensor_list)
                all_nics_iso.append(new_data.nics_iso)

            if write_bdf_flag:
                # Package the compiled trajectory safely into a single unified MoleculeData instance
                data = MoleculeData(
                                name=f"{o_file}.bdf",
                                atom_points=all_atom_points,
                                atom_types=all_atom_types,
                                tensor_list=all_tensor_list,
                                nics_iso=all_nics_iso)
                # Freeze the current grid topology directly into the object metadata before saving!
                # Freeze metadata directly into the object before serializing
                data.energies = list(np.zeros(len(all_atom_points)))
                data.type = 'bdf'
                data.bdf_type = 'nics'
                data.grid_topology = nics_grid.lower().strip()

                # 3. WRITE THE COMPACT BINARY FILE FOR FUTURE SPEEDUPS:
                bdf_filename = f"{o_file}.bdf"
                # BatchMolData.write_bdf(bdf_filename, parsed_data)
                if BatchMolData.write_bdf(bdf_filename, data):
                    click.echo(f"💾 Storage Hygiene: Compiled binary checkpoint '{bdf_filename}' successfully written.")
                    click.echo("   👉 Large, memory-intensive raw text logs can now be safely archived or deleted!")

            if bdf_only:
                click.echo("⚡ '--bdf_only' active: Skipping POV-Ray/Blender scene export.")
                return
        
        else:
            click.echo("❌ Error: NICS visualization requires raw log files (.out, .log) or a compiled binary (.bdf)!", err=True)
            return

        # ---------------------------------------------------------------------
        # DEDICATED NICS OUTPUT ENGINE TREE (Interpolated Surface Engine)
        # ---------------------------------------------------------------------
        # Due to customized grid interpolation for NICS_zz normal arrows, 
        # this branch utilizes its own unique PyVista mesh aggregation loop.
        
        real_mask = np.array(data.atom_types[0]) > 0
        
        if output_mode == 'pov':
            click.echo("🎬 Exporting interpolated NICS surface to POV-Ray *.inc...")
            n_steps = len(data.atom_points)
            p_bar = tqdm(range(n_steps), file=sys.stdout)
            with silence_c_stderr():
                plotter = pv.Plotter(off_screen=True)
            header_esp(f"{o_file}.inc",obj_name, n_steps, trans)

            export_pov_colorbar(f"{o_file}.inc", cmap, [v_min_final,v_max_final], nics_type)
            header_mol(f"{o_file}.inc") # export atom and bond section

            for i in p_bar:
                p_bar.set_description(f"Processing frame {i+1}/{n_steps}")

                if nics_type in {'zz', 'iso'}:
                    nics_surf, scalar_title, _, _, _ = plot_nics_data(data.atom_types[i], data.atom_points[i], 
                                nics_grid, nics_type, data.tensor_list[i], data.nics_iso[i])
                elif nics_type in {'ellipsoid', 'dumbbell'}:
                    rep_type = nics_type
                    visual_obj, _, _ = plot_tensor(data.atom_types[i], data.atom_points[i], 
                                                        data.tensor_list[i], rep_type, scale)
                    meshes_to_combine = [mesh for mesh in visual_obj]
                    nics_surf = meshes_to_combine[0].merge(meshes_to_combine[1:])
                    scalar_title="NICS_Tensor"
                
                mesh_args = {
                    "mesh":nics_surf,
                    "scalars":scalar_title,
                    "cmap":cmap, 
                    "clim":[v_min_final, v_max_final], 
                    "opacity":trans,
                    "smooth_shading":True
                    }
                with silence_c_stderr():
                    plotter.clear_actors()
                    nics_mesh = plotter.add_mesh(**mesh_args)

                export_pov_mol(data.atom_points[i][real_mask], data.atom_types[i][real_mask], cpk_colors=cpk_colors,
                            filename=f"{o_file}.inc", idx=i)
                export_pov_esp(nics_mesh, filename=f"{o_file}.inc",object_name=obj_name, 
                            cmap_name=cmap, clim=[v_min_final,v_max_final],idx=i) 

            print(f"\nDone! POV-Ray *.inc File written to {o_file}.inc")

        elif output_mode == 'bld':
            click.echo("🎨 Exporting interpolated NICS trajectory to Blender Multi-File *.glb...")
            # Scalabar
            cb_pl = pv.Plotter(off_screen=True)

            cb_group = create_3d_colorbar_group(v_min_final, v_max_final, nics_type, cmap)
            
            for mesh, base_name, kwargs in cb_group:
                cb_pl.add_mesh(mesh, name=base_name, **kwargs)
            try:
                cb_pl.export_gltf(f"{o_file}_scalebar.glb")
                print(f"Scalebar written: {o_file}_scalebar.glb")
            except Exception as e:
                print(f"Error writing Scalebar: {e}")

            # Trajectory Export
            n_steps = len(data.atom_points)
            p_bar = tqdm(range(n_steps), file=sys.stdout)
            for i in p_bar:
                p_bar.set_description(f"Processing frame {i+1}/{n_steps}")
                pl = pv.Plotter() #!!! 

                comb_mesh = draw_mol(data.atom_points[i][real_mask], data.atom_types[i][real_mask], cpk_colors)
                pl.add_mesh(comb_mesh, name=f"mol_{i:03d}", scalars="RGB", rgb=True, smooth_shading=True)

                if nics_type in {'zz', 'iso'}:
                    nics_surf, scalar_title, _, _, _ = plot_nics_data(data.atom_types[i], data.atom_points[i], 
                                nics_grid, nics_type, data.tensor_list[i], data.nics_iso[i])
                elif nics_type in {'ellipsoid', 'dumbbell'}:
                    rep_type = nics_type
                    visual_obj, _, _ = plot_tensor(data.atom_types[i], data.atom_points[i], 
                                                        data.tensor_list[i], rep_type, scale)
                    meshes_to_combine = [mesh for mesh in visual_obj]
                    nics_surf = meshes_to_combine[0].merge(meshes_to_combine[1:])
                    scalar_title="NICS_Tensor"

                if nics_grid in ['plane', 'radial']:
                    
                    # 1. Convert the StructuredGrid plane into a clean PolyData mesh
                    poly_plane = nics_surf.extract_surface()
                
                    # 2. Compute the exact out-of-plane normal vector of your slice
                    # This ensures we extrude perfectly perpendicular to the plane angle!
                    # (Fallback to Z-axis if normals are not pre-calculated)
                    if "Normals" not in poly_plane.point_data:
                        poly_plane.compute_normals(inplace=True, cell_normals=False)
                
                    mean_normal = np.mean(poly_plane.point_data["Normals"], axis=0)
                
                    # 3. FIX: Extrude the flat sheet by a tiny fraction (0.005 Angstrom)
                    # This creates an ultra-thin volumetric wafer with a true top and bottom face.
                    # VTK cannot collapse this in the GLTF stream, forcing color tags on BOTH sides!
                    export_surface = poly_plane.extrude(vector=mean_normal * 0.005, capping=True)
    
                elif nics_grid in ['ellipsoid', 'iso', 'bq_zmat']:
                    # Extract the volumetric surface mesh (RBF shell or Inertia Ellipsoid)
                    # === THE DEFINITIVE OUTSIDE-OUT MESH FIX ===
                    # 1. Create a deep memory copy to ensure the interactive live-GUI remains completely untouched
                    export_surface = nics_surf.copy(deep=True)
                    
                    # 2. Triangulate all faces and merge duplicate vertices to clean up topological noise in RAM
                    # This converts the parametric grid into a flawless, unified triangular surface mesh
                    export_surface = export_surface.triangulate()
                    export_surface = export_surface.clean()
                    
                    # 3. Compute high-precision geometric surface normals on both cell and point datasets
                    export_surface.compute_normals(cell_normals=True, point_normals=True, inplace=True)
                    
                    # 4. CRITICAL GRAPHICS TRICK: Invert the surface normal vectors by 180 degrees!
                    # This forces the mathematical front faces to point OUTWARDS into space, ensuring that 
                    # Blender correctly intercepts lighting rays on the outer shell rather than rendering it inside-out.
                    #export_surface.flip_normals()
                    export_surface.flip_faces(inplace=True)

                mesh_args = {
                    "mesh":export_surface,
                    "scalars":scalar_title,
                    "cmap":cmap, 
                    "clim":[v_min_final, v_max_final], 
                    "opacity":trans,
                    "smooth_shading":True
                }
                pl.add_mesh(name=f"surf_{i:03d}",**mesh_args)

                pl.export_gltf(f"{o_file}_{i:03d}.glb")

            print(f"\nDone! Multi-file GLB written to {o_file}_*.glb")
            try: 
                generate_blender_script_esp_multi(o_file)
                print(f"Setup and Animate Blender-Script written: {o_file}_setup.py")
            except Exception as e:
                print(f"Error writing Setup Script: {e}")
            
        elif output_mode == 'bld-one':
            click.echo("📦 Exporting interpolated NICS framework to Blender OneFile *.glb...")
            # Scalabar
            cb_pl = pv.Plotter(off_screen=True)

            cb_group = create_3d_colorbar_group(v_min_final, v_max_final , nics_type, cmap)
            for mesh, base_name, kwargs in cb_group:
                cb_pl.add_mesh(mesh, name=base_name, **kwargs)
            try:
                cb_pl.export_gltf(f"{o_file}_scalebar.glb")
                print(f"Scalebar written: {o_file}_scalebar.glb")
            except Exception as e:
                print(f"Error writing Scalebar: {e}")
            # Trajectory Export
            n_steps = len(data.atom_points)
            p_bar = tqdm(range(n_steps), file=sys.stdout)
            pl = pv.Plotter(off_screen=True) # one plotter for all frames
            for i in p_bar:
                p_bar.set_description(f"Processing frame {i+1}/{n_steps}")

                comb_mesh = draw_mol(data.atom_points[i][real_mask], data.atom_types[i][real_mask], cpk_colors)
                pl.add_mesh(comb_mesh, name=f"mol_{i:03d}", scalars="RGB", rgb=True, smooth_shading=True)
                
                if nics_type in {'zz', 'iso'}:
                    nics_surf, scalar_title, _, _, _ = plot_nics_data(data.atom_types[i], data.atom_points[i], 
                            nics_grid, nics_type, data.tensor_list[i], data.nics_iso[i])
                elif nics_type in {'ellipsoid', 'dumbbell'}:
                    rep_type = nics_type
                    visual_obj, _, _ = plot_tensor(data.atom_types[i], data.atom_points[i], 
                                                        data.tensor_list[i], rep_type, scale)
                    meshes_to_combine = [mesh for mesh in visual_obj]
                    nics_surf = meshes_to_combine[0].merge(meshes_to_combine[1:])
                    scalar_title="NICS_Tensor"
                
                if nics_grid in ['plane', 'radial']:
                
                    # 1. Convert the StructuredGrid plane into a clean PolyData mesh
                    poly_plane = nics_surf.extract_surface(algorithm='dataset_surface')
                
                    # 2. Compute the exact out-of-plane normal vector of your slice
                    # This ensures we extrude perfectly perpendicular to the plane angle!
                    # (Fallback to Z-axis if normals are not pre-calculated)
                    if "Normals" not in poly_plane.point_data:
                        poly_plane.compute_normals(inplace=True, cell_normals=False)
                
                    mean_normal = np.mean(poly_plane.point_data["Normals"], axis=0)
                
                    # 3. FIX: Extrude the flat sheet by a tiny fraction (0.005 Angstrom)
                    # This creates an ultra-thin volumetric wafer with a true top and bottom face.
                    # VTK cannot collapse this in the GLTF stream, forcing color tags on BOTH sides!
                    export_surface = poly_plane.extrude(vector=mean_normal * 0.005, capping=True)
                
                elif nics_grid in ['ellipsoid', 'iso', 'bq_zmat']:
                    # Extract the volumetric surface mesh (RBF shell or Inertia Ellipsoid)
                    # === THE DEFINITIVE OUTSIDE-OUT MESH FIX ===
                    # 1. Create a deep memory copy to ensure the interactive live-GUI remains completely untouched
                    export_surface = nics_surf.copy(deep=True)
                
                    # 2. Triangulate all faces and merge duplicate vertices to clean up topological noise in RAM
                    # This converts the parametric grid into a flawless, unified triangular surface mesh
                    export_surface = export_surface.triangulate()
                    export_surface = export_surface.clean()
                
                    # 3. Compute high-precision geometric surface normals on both cell and point datasets
                    export_surface.compute_normals(cell_normals=True, point_normals=True, inplace=True)
                
                    # 4. CRITICAL GRAPHICS TRICK: Invert the surface normal vectors by 180 degrees!
                    # This forces the mathematical front faces to point OUTWARDS into space, ensuring that 
                    # Blender correctly intercepts lighting rays on the outer shell rather than rendering it inside-out.
                    #export_surface.flip_normals()
                    export_surface.flip_faces(inplace=True)
                
                mesh_args = {
                    "mesh":export_surface,
                    "scalars":scalar_title,
                    "cmap":cmap, 
                    "clim":[v_min_final, v_max_final], 
                    "opacity":trans,
                    "smooth_shading":True
                }
                pl.add_mesh(name=f"surf_{i:03d}", **mesh_args)
            
            # 4. EXPORT
            output_path = f"{o_file}.glb"
            pl.export_gltf(output_path)
            pl.close()
            print(f"\nDone! One-file GLB written to {output_path}")

            # 5. SCRIPT GENERATION
            try:
                generate_blender_script_esp_one(output_path)
                print(f"Setup and Animate Blender-Script written: {o_file}_setup.py")
            except Exception as e:
                print(f"Error writing Setup Script: {e}")
                
        return

    # =====================================================================
    # BRANCH 3: TRAJECTORY TO MOLDEN CONVERSION INTERACTION ('xyz2molden')
    # =====================================================================
    elif execution_type == 'xyz2molden':
        click.echo("🧬 OrbVista Pipeline: Syncing trajectory coordinates into sequential MOLDEN framework structures...")
        if ext not in ['.xyz', '.bxyz', '.fxyz']:
            click.echo("❌ Integrity Error: Trj conversion workflow requires an input coordinate trajectory (.xyz, .bxyz, .fxyz)!", err=True)
            return

        data = MoleculeData.from_xyz(files[0])

        split_funcs = {
                    'orca': create_template_orca,
                    'nwchem': create_template_nwchem,
                    'psi4': create_template_pyscf # uses Psi4 template here
                }
        if qc_target not in split_funcs:
            click.echo("❌ Integrity Error: Invalid QC Target, chose from 'orca', 'nwchem' or 'psi4'")
            return
        
        if ctx.get_parameter_source('o_file') == click.core.ParameterSource.DEFAULT:
            f_name = files[0]  # no filename provide, xyz input file basename will be used
            click.echo(f"ℹ️ Notice: Input File {f_name} will be used as reference for Batch Script")
        else:
            f_name = f"{o_file}.xyz"  # user specific filename provided
            export_xyz(data, f_name, "Bq")
            click.echo(f"ℹ️ Notice: New File {f_name} created as reference for Batch Script")

        script_name = split_funcs[qc_target](f"{f_name}", ver_no, mode='molden')

        click.echo(f"ℹ️ Notice: Batch Script written to {script_name}")
        return
    # =====================================================================
    # BRANCH 4: STANDARD SCALAR/VECTOR FIELD PLOTTING (mo, esp, spin)
    # =====================================================================
    else:
        click.echo(f"📊 OrbVista Pipeline: Initializing standard plotting layout for visual mode '{execution_type}'...")

        if ext == '.bdf':
            click.echo(f"⚡ Fast-loading compiled binary trajectory dataset: '{first_file}'")
            try:
                data = BatchMolData.load_bdf(first_file)
                stored_type = getattr(data, 'bdf_type', execution_type)
                if stored_type != execution_type:
                    click.echo(f"ℹ️ Notice: Overriding '--type {execution_type}' with BDF-embedded type '{stored_type}'.")
                    execution_type = stored_type
            except Exception as e:
                click.echo(f"❌ Critical Error loading BDF file: {e}", err=True)
                return

            if execution_type in {"mo", "spin"}:
                color_pos = "#F60505F3"
                color_neg = "#5207F3F3"
                rgb_pos = pv.Color(color_pos).float_rgb
                rgb_neg = pv.Color(color_neg).float_rgb

            length = len(data.atom_points)
            click.echo(f"✅ Loaded {length} frames for mode '{execution_type}'. Rendering to '{output_mode}'...")

            def unpack_mesh(packed, scalar_name="Scalar"):
                if not packed:
                    return None
                m = pv.PolyData(packed["vertices"], packed["faces"])
                if "scalars" in packed:
                    m.point_data[scalar_name] = packed["scalars"]
                return m

            if output_mode == "pov":
                match execution_type:
                    case "mo":
                        header_mo(rgb_pos, rgb_neg, f"{o_file}.inc", obj_name, length, trans)
                    case "esp":
                        header_esp(f"{o_file}.inc", obj_name, length, trans)
                        export_pov_colorbar(f"{o_file}.inc", cmap, [v_min_final, v_max_final], execution_type)
                    case "spin":
                        header_spin(rgb_pos, rgb_neg, f"{o_file}.inc", obj_name, length, trans)
                    case "spin-m":
                        header_spin_mapped(f"{o_file}.inc", obj_name, length, trans)
                        export_pov_colorbar(f"{o_file}.inc", cmap, [v_min_final, v_max_final], execution_type)
                header_mol(f"{o_file}.inc")
                with silence_c_stderr():
                    plotter = pv.Plotter(off_screen=True)
                try:
                    for i in tqdm(range(length), desc="Rendering BDF to POV-Ray", file=sys.stdout):
                        atom_points, atom_types = data.atom_points[i], data.atom_types[i]
                        surf_entry = data.surfaces[i]
                        export_pov_mol(atom_points, atom_types, cpk_colors=cpk_colors, filename=f"{o_file}.inc", idx=i + 1)

                        if execution_type in {"mo", "spin"}:
                            mesh1 = unpack_mesh(surf_entry["pos"])
                            mesh2 = unpack_mesh(surf_entry["neg"])
                            export_pov_mo(mesh1, mesh2, filename=f"{o_file}.inc", object_name=obj_name, idx=i + 1)
                        elif execution_type in {"esp", "spin-m"}:
                            esp_mesh = unpack_mesh(surf_entry, scalar_name="Scalar")
                            with silence_c_stderr():
                                plotter.clear_actors()
                                actor = plotter.add_mesh(esp_mesh, scalars="Scalar", cmap=cmap,
                                                        clim=[v_min_final, v_max_final], opacity=trans, smooth_shading=True)
                            export_pov_esp(actor, filename=f"{o_file}.inc", object_name=obj_name,
                                           cmap_name=cmap, clim=[v_min_final, v_max_final], idx=i + 1)
                finally:
                    plotter.close()
                    plotter.deep_clean()

            elif output_mode == "bld":
                if execution_type in {"esp", "spin-m"}:
                    cb_pl = pv.Plotter(off_screen=True)
                    cb_group = create_3d_colorbar_group(v_min_final, v_max_final, execution_type, cmap)
                    for mesh, base_name, kwargs in cb_group:
                        cb_pl.add_mesh(mesh, name=base_name, **kwargs)
                    try:
                        cb_pl.export_gltf(f"{o_file}_scalebar.glb")
                        print(f"Scalebar written: {o_file}_scalebar.glb")
                    except Exception as e:
                        print(f"Error writing Scalebar: {e}")
                    finally:
                        cb_pl.close()
                        cb_pl.deep_clean()

                for i in tqdm(range(length), desc="Rendering BDF to Blender Multi-GLB", file=sys.stdout):
                    pl = pv.Plotter(off_screen=True)
                    try:
                        atom_points, atom_types = data.atom_points[i], data.atom_types[i]
                        surf_entry = data.surfaces[i]

                        comb_mesh = draw_mol(atom_points, atom_types, cpk_colors)
                        pl.add_mesh(comb_mesh, name=f"mol_{i:03d}", scalars="RGB", rgb=True, smooth_shading=True)

                        match execution_type:
                            case "mo":
                                mesh1 = unpack_mesh(surf_entry["pos"])
                                mesh2 = unpack_mesh(surf_entry["neg"])
                                pl.add_mesh(mesh1, name=f"orb_pos_{i:03d}", color=color_pos)
                                pl.add_mesh(mesh2, name=f"orb_neg_{i:03d}", color=color_neg)
                            case "esp":
                                esp_mesh = unpack_mesh(surf_entry, scalar_name="Scalar")
                                pl.add_mesh(esp_mesh, name=f"esp_{i:03d}", scalars="Scalar", cmap=cmap,
                                            clim=[v_min_final, v_max_final], opacity=trans, smooth_shading=True)
                            case "spin":
                                mesh1 = unpack_mesh(surf_entry["pos"])
                                mesh2 = unpack_mesh(surf_entry["neg"])
                                pl.add_mesh(mesh1, name=f"spin_pos_{i:03d}", color=color_pos)
                                pl.add_mesh(mesh2, name=f"spin_neg_{i:03d}", color=color_neg)
                            case "spin-m":
                                esp_mesh = unpack_mesh(surf_entry, scalar_name="Scalar")
                                pl.add_mesh(esp_mesh, name=f"spin-m_{i:03d}", scalars="Scalar", cmap=cmap,
                                            clim=[v_min_final, v_max_final], opacity=trans, smooth_shading=True)

                        pl.export_gltf(f"{o_file}_{i:03d}.glb")
                    finally:
                        pl.close()
                        pl.deep_clean()

                print(f"\nDone! Multi-file GLB written to {o_file}_*.glb")
                try:
                    match execution_type:
                        case "mo" | "spin":
                            generate_blender_script(o_file)
                        case "esp" | "spin-m":
                            generate_blender_script_esp_multi(o_file)
                    print(f"Setup and Animate Blender-Script written: {o_file}_setup.py")
                except Exception as e:
                    print(f"Error writing Setup Script: {e}")
            
            elif output_mode == "bld-one":
                if execution_type in {"esp", "spin-m"}:
                    cb_pl = pv.Plotter(off_screen=True)
                    cb_group = create_3d_colorbar_group(v_min_final, v_max_final, execution_type, cmap)
                    for mesh, base_name, kwargs in cb_group:
                        cb_pl.add_mesh(mesh, name=base_name, **kwargs)
                    try:
                        cb_pl.export_gltf(f"{o_file}_scalebar.glb")
                        print(f"Scalebar written: {o_file}_scalebar.glb")
                    except Exception as e:
                        print(f"Error writing Scalebar: {e}")
                    finally:
                        cb_pl.close()
                        cb_pl.deep_clean()

                pl = pv.Plotter(off_screen=True)
                try:
                    for i in tqdm(range(1, length + 1), desc="Rendering BDF to Blender One-GLB", file=sys.stdout):
                        idx_0 = i - 1
                        atom_points, atom_types = data.atom_points[idx_0], data.atom_types[idx_0]
                        surf_entry = data.surfaces[idx_0]

                        comb_mesh = draw_mol(atom_points, atom_types, cpk_colors)
                        pl.add_mesh(comb_mesh, name=f"mol_{i:03d}", label="MAT_MOLECULE", scalars="RGB", rgb=True, smooth_shading=True)

                        match execution_type:
                            case "mo":
                                m1 = unpack_mesh(surf_entry["pos"])
                                m2 = unpack_mesh(surf_entry["neg"])
                                pl.add_mesh(m1, name=f"orb_pos_{i:03d}", color=color_pos)
                                pl.add_mesh(m2, name=f"orb_neg_{i:03d}", color=color_neg)
                                pl.add_mesh(pv.PolyData([0.0, 0.0, 0.0]), name=f"esp{i:03d}")
                            case "esp":
                                esp_mesh = unpack_mesh(surf_entry, scalar_name="Scalar")
                                esp_mesh.set_active_scalars("Scalar")
                                pl.add_mesh(esp_mesh, name=f"esp_{i:03d}", scalars="Scalar",
                                            cmap=cmap, clim=[v_min_final, v_max_final], opacity=trans)
                            case "spin":
                                m1 = unpack_mesh(surf_entry["pos"])
                                m2 = unpack_mesh(surf_entry["neg"])
                                pl.add_mesh(m1, name=f"spin_pos_{i:03d}", color=color_pos)
                                pl.add_mesh(m2, name=f"spin_neg_{i:03d}", color=color_neg)
                                pl.add_mesh(pv.PolyData([0.0, 0.0, 0.0]), name=f"esp{i:03d}")
                            case "spin-m":
                                sm_mesh = unpack_mesh(surf_entry, scalar_name="Scalar")
                                sm_mesh.set_active_scalars("Scalar")
                                pl.add_mesh(sm_mesh, name=f"spin-m_{i:03d}", scalars="Scalar",
                                            cmap=cmap, clim=[v_min_final, v_max_final], opacity=trans)

                    output_path = f"{o_file}.glb"
                    pl.export_gltf(output_path)
                    print(f"\nDone! One-file GLB written to {output_path}")
                finally:
                    pl.close()
                    pl.deep_clean()

                try:
                    match execution_type:
                        case "mo" | "spin":
                            generate_blender_script_one(output_path)
                        case "esp" | "spin-m":
                            generate_blender_script_esp_one(output_path)
                    print(f"Setup and Animate Blender-Script written: {o_file}_setup.py")
                except Exception as e:
                    print(f"Error writing Setup Script: {e}")

            return # Terminate and skip following grid calculations
        ########
        ### molden/fchk files as Input
        ########

        # separate BDF Export (--bdf_only)
        if bdf_only:
            # initialize BDF Collector
            bdf_rec = BdfCollector(enabled=write_bdf_flag, bdf_type=execution_type)
            click.echo(f"⚡ '--bdf_only' active: Compiling '{o_file}.bdf' without POV-Ray/Blender scene export...")
            if i_files:
                p_bar = tqdm(i_files, file=sys.stdout)
                old_mo_coeffs = None
                for i, name in enumerate(p_bar, start=1):
                    p_bar.set_description(f"processing {name}")
                    ext_f = name.split('.')[-1]
                    if ext_f == 'molden':
                        new_data = MoleculeData.from_molden(name)
                    elif ext_f == 'fchk':
                        new_data = MoleculeData.from_fchk(name)
                    else:
                        print(f"invalid input format: {ext_f}")
                        sys.exit(1)

                    atom_points = new_data.atom_points
                    atom_types = new_data.atom_types

                    match execution_type:
                        case "mo":
                            if old_mo_coeffs is not None:
                                if isinstance(new_data.mo_coeff, (list, tuple)):
                                    fix_orbital_phase(new_data.mo_coeff[spin], old_mo_coeffs[spin])
                                elif new_data.mo_coeff.shape == old_mo_coeffs.shape:
                                    fix_orbital_phase(new_data.mo_coeff, old_mo_coeffs)
                            old_mo_coeffs = np.copy(new_data.mo_coeff)
                            mesh1, mesh2 = mo_batch(new_data, orb_index=orb_index, spin_idx=spin, padding=padding,
                                                    iso_level=iso_level, nx=nx, ny=ny, nz=nz)
                            bdf_rec.add_dual_mesh(atom_points, atom_types, mesh1, mesh2)

                        case "esp":
                            esp_mesh, active_scalar = draw_esp_molden(new_data, iso_val=iso_level, nx=nx, ny=ny, nz=nz, padding=padding)
                            bdf_rec.add_scalar_mesh(atom_points, atom_types, esp_mesh, scalar_name=active_scalar)

                        case "spin":
                            mesh1, mesh2 = draw_spin(new_data, iso_val=iso_level, nx=nx, ny=ny, nz=nz, padding=padding)
                            bdf_rec.add_dual_mesh(atom_points, atom_types, mesh1, mesh2)

                        case "spin-m":
                            esp_mesh, active_scalar = draw_spin_mapped(new_data, iso_val=iso_level, nx=nx, ny=ny, nz=nz, padding=padding)
                            bdf_rec.add_scalar_mesh(atom_points, atom_types, esp_mesh, scalar_name=active_scalar)
            # save bdf file
            bdf_rec.save(o_file)
            return
  
        # prepare BDF Collector
        bdf_rec = BdfCollector(enabled=write_bdf_flag, bdf_type=execution_type)

        if output_mode == "pov":

            #prepare header section
            match execution_type:    # export general information and variable declaration
                case "mo":
                    header_mo(rgb_pos, rgb_neg, f"{o_file}.inc",obj_name,length,trans)
                case "esp":
                    header_esp(f"{o_file}.inc",obj_name, length,trans)
                    export_pov_colorbar(f"{o_file}.inc", cmap, [v_min_final,v_max_final], execution_type)
                case "spin":
                    header_spin(rgb_pos, rgb_neg,f"{o_file}.inc",obj_name,length,trans)
                case "spin-m":
                    header_spin_mapped(f"{o_file}.inc",obj_name, length,trans)
                    export_pov_colorbar(f"{o_file}.inc", cmap, [v_min_final,v_max_final], execution_type)
            header_mol(f"{o_file}.inc") # export atom and bond section
            with silence_c_stderr():
                plotter = pv.Plotter(off_screen=True)
            if i_files:
                p_bar = tqdm(i_files, file=sys.stdout)
                old_mo_coeffs = None
                for i, name in enumerate(p_bar, start=1):
                    p_bar.set_description(f"processing {name}")
                    ext = name.split('.')[-1]
                    if ext == 'molden':
                        new_data=MoleculeData.from_molden(name)
                    elif ext == 'fchk':
                        new_data=MoleculeData.from_fchk(name)
                    else: 
                        print(f"invalid input format: {ext}")
                        sys.exit(1)

                    atom_points = new_data.atom_points
                    atom_types = new_data.atom_types
                
                    match execution_type:
                        case "mo": 
                            if old_mo_coeffs is not None:  
                                if isinstance(new_data.mo_coeff, (list, tuple)):
                                # UHF/UKS: Select coefficients for the specific spin channel
                                    fix_orbital_phase(new_data.mo_coeff[spin], old_mo_coeffs[spin])
                                else:
                                # RHF/RKS: Only one set of coefficients exists
                                    if new_data.mo_coeff.shape == old_mo_coeffs.shape:
                                        fix_orbital_phase(new_data.mo_coeff, old_mo_coeffs)
                            old_mo_coeffs = np.copy(new_data.mo_coeff) # for comparison of orbital phases
                            
                            mesh1, mesh2 = mo_batch(new_data, orb_index=orb_index,spin_idx=spin, padding= padding, 
                                                    iso_level=iso_level, nx = nx, ny = ny, nz = nz) 
                            #bdf
                            bdf_rec.add_dual_mesh(atom_points, atom_types, mesh1, mesh2)
                            
                            export_pov_mol(atom_points, atom_types,cpk_colors=cpk_colors,
                                        filename=f"{o_file}.inc", idx=i)
                            export_pov_mo(mesh1, mesh2,filename=f"{o_file}.inc", 
                                object_name=obj_name, idx=i)
                        case "esp":
                            esp_mesh, active_scalar = draw_esp_molden(new_data,iso_val=iso_level, nx=nx, ny=ny, nz=nz, padding=padding)
                            
                            #bdf
                            bdf_rec.add_scalar_mesh(atom_points, atom_types, esp_mesh, scalar_name=active_scalar) # bzw. den aktiven Scalar-Namen
                            mesh_args = {
                                "mesh":esp_mesh,
                                "scalars":active_scalar,
                                "cmap":cmap, 
                                "clim":[v_min_final, v_max_final], 
                                "opacity":trans,
                                "smooth_shading":True
                                }
                            plotter.clear_actors()
                            ESP_mesh = plotter.add_mesh(**mesh_args)
                            export_pov_mol(atom_points, atom_types,cpk_colors=cpk_colors,
                                        filename=f"{o_file}.inc", idx=i)
                            export_pov_esp(ESP_mesh, filename=f"{o_file}.inc",object_name=obj_name, 
                                        cmap_name=cmap, clim=[v_min_final,v_max_final],idx=i)  
                        case "spin":
                            mesh1, mesh2 = draw_spin(new_data,iso_val=iso_level, nx=nx, ny=ny, nz=nz, padding=padding)
                            #bdf
                            bdf_rec.add_dual_mesh(atom_points, atom_types, mesh1, mesh2)
                            export_pov_mol(atom_points, atom_types,cpk_colors=cpk_colors,
                                        filename=f"{o_file}.inc", idx=i)
                            export_pov_mo(mesh1, mesh2,filename=f"{o_file}.inc", 
                                object_name=obj_name, idx=i)
                        case "spin-m":
                            esp_mesh, active_scalar = draw_spin_mapped(new_data,iso_val=iso_level,nx=nx,ny=ny,nz=nz,padding=padding)
                            #bdf
                            bdf_rec.add_scalar_mesh(atom_points, atom_types, esp_mesh, scalar_name=active_scalar) # bzw. den aktiven Scalar-Namen
                            mesh_args = {
                                "mesh":esp_mesh,
                                "scalars":active_scalar,
                                "cmap":cmap, 
                                "clim":[v_min_final, v_max_final], 
                                "opacity":trans,
                                "smooth_shading":True
                                }
                            plotter.clear_actors()
                            ESP_mesh = plotter.add_mesh(**mesh_args) 
                            export_pov_mol(atom_points, atom_types,cpk_colors=cpk_colors,
                                        filename=f"{o_file}.inc", idx=i)
                            export_pov_esp(ESP_mesh, filename=f"{o_file}.inc",object_name=obj_name, 
                                        cmap_name=cmap, clim=[v_min_final,v_max_final],idx=i) 
                print(f"\nDone! POV-Ray *.inc File written to {o_file}.inc")
        
        elif output_mode == "bld":
            # Scalebar
            if execution_type in ["esp", "spin-m"]:
                cb_pl = pv.Plotter(off_screen=True)
                cb_group = create_3d_colorbar_group(v_min_final, v_max_final, execution_type, cmap)
                for mesh, base_name, kwargs in cb_group:
                    cb_pl.add_mesh(mesh, name=base_name, **kwargs)
                try:
                    cb_pl.export_gltf(f"{o_file}_scalebar.glb")
                    print(f"Scalebar written: {o_file}_scalebar.glb")
                except Exception as e:
                    print(f"Error writing Scalebar: {e}")
                finally:
                    cb_pl.close()
                    cb_pl.deep_clean()

            # Export
            if i_files:
                p_bar = tqdm(i_files, file=sys.stdout)
                old_mo_coeffs = None
                for i, name in enumerate(p_bar):  # start i=0
                    p_bar.set_description(f"processing {name}")
                    ext = name.split('.')[-1]
                    if ext == 'molden':
                        new_data = MoleculeData.from_molden(name)
                    elif ext == 'fchk':
                        new_data = MoleculeData.from_fchk(name)
                    else: 
                        print(f"invalid input format: {ext}")
                        sys.exit(1)

                    pl = pv.Plotter(off_screen=True)
                    try:
                        atom_points = new_data.atom_points
                        atom_types = new_data.atom_types

                        comb_mesh = draw_mol(atom_points, atom_types, cpk_colors)
                        pl.add_mesh(comb_mesh, name=f"mol_{i:03d}", scalars="RGB", rgb=True, smooth_shading=True)

                        match execution_type:
                            case "mo":
                                if old_mo_coeffs is not None:  
                                    if isinstance(new_data.mo_coeff, (list, tuple)):
                                        fix_orbital_phase(new_data.mo_coeff[spin], old_mo_coeffs[spin])
                                    else:
                                        if new_data.mo_coeff.shape == old_mo_coeffs.shape:
                                            fix_orbital_phase(new_data.mo_coeff, old_mo_coeffs)
                                old_mo_coeffs = np.copy(new_data.mo_coeff)
                                mesh1, mesh2 = mo_batch(new_data, orb_index=orb_index, spin_idx=spin, 
                                                        iso_level=iso_level, nx=nx, ny=ny, nz=nz, padding=padding)
                                bdf_rec.add_dual_mesh(atom_points, atom_types, mesh1, mesh2)
                                pl.add_mesh(mesh1, name=f"orb_pos_{i:03d}", color=color_pos)
                                pl.add_mesh(mesh2, name=f"orb_neg_{i:03d}", color=color_neg)

                            case "esp":
                                esp_mesh, active_scalar = draw_esp_molden(new_data, iso_val=iso_level,
                                                                          nx=nx, ny=ny, nz=nz, padding=padding)
                                bdf_rec.add_scalar_mesh(atom_points, atom_types, esp_mesh, scalar_name=active_scalar)
                                mesh_args = {
                                    "mesh": esp_mesh,
                                    "scalars": active_scalar,
                                    "cmap": cmap, 
                                    "clim": [v_min_final, v_max_final], 
                                    "opacity": trans,
                                    "smooth_shading": True
                                }
                                pl.add_mesh(name=f"esp_{i:03d}", **mesh_args)

                            case "spin":
                                mesh1, mesh2 = draw_spin(new_data, iso_val=iso_level, nx=nx, ny=ny, nz=nz, padding=padding)
                                bdf_rec.add_dual_mesh(atom_points, atom_types, mesh1, mesh2)
                                pl.add_mesh(mesh1, name=f"spin_pos_{i:03d}", color=color_pos)
                                pl.add_mesh(mesh2, name=f"spin_neg_{i:03d}", color=color_neg)

                            case "spin-m":
                                esp_mesh, active_scalar = draw_spin_mapped(new_data, iso_val=iso_level, nx=nx, ny=ny,
                                                                           nz=nz, padding=padding)
                                bdf_rec.add_scalar_mesh(atom_points, atom_types, esp_mesh, scalar_name=active_scalar)
                                mesh_args = {
                                    "mesh": esp_mesh,
                                    "scalars": active_scalar,
                                    "cmap": cmap, 
                                    "clim": [v_min_final, v_max_final], 
                                    "opacity": trans,
                                    "smooth_shading": True
                                }
                                pl.add_mesh(name=f"spin-m_{i:03d}", **mesh_args)  
                    
                        pl.export_gltf(f"{o_file}_{i:03d}.glb")
                    finally:
                        pl.close()
                        pl.deep_clean()

                print(f"\nDone! Multi-file GLB written to {o_file}_*.glb")
                try: 
                    match execution_type:
                        case "mo" | "spin":
                            generate_blender_script(o_file)
                        case "esp" | "spin-m":
                            generate_blender_script_esp_multi(o_file)
                    print(f"Setup and Animate Blender-Script written: {o_file}_setup.py")
                except Exception as e:
                    print(f"Error writing Setup Script: {e}")

        elif output_mode == "bld-one":
            # Scalebar
            if execution_type in ["esp", "spin-m"]:
                cb_pl = pv.Plotter(off_screen=True)
                cb_group = create_3d_colorbar_group(v_min_final, v_max_final, type, cmap)
                for mesh, base_name, kwargs in cb_group:
                    cb_pl.add_mesh(mesh, name=base_name, **kwargs)
                try:
                    cb_pl.export_gltf(f"{o_file}_scalebar.glb")
                    print(f"Scalebar written: {o_file}_scalebar.glb")
                except Exception as e:
                    print(f"Error writing Scalebar: {e}")
                finally:
                    cb_pl.close()
                    cb_pl.deep_clean()

            # Export
            if i_files:
                pl = pv.Plotter(off_screen=True)  # one plotter for all frames
                p_bar = tqdm(i_files, file=sys.stdout)
                old_mo_coeffs = None
                
                for i, name in enumerate(p_bar, start=1):
                    p_bar.set_description(f"Batch-Processing {name}")
                    ext = name.split('.')[-1]
                    if ext == 'molden':
                        new_data = MoleculeData.from_molden(name)
                    elif ext == 'fchk':
                        new_data = MoleculeData.from_fchk(name)
                    else: 
                        print(f"invalid input format: {ext}")
                        sys.exit(1)
                    
                    atom_points = new_data.atom_points
                    atom_types = new_data.atom_types

                    # 1. MOLECULE
                    comb_mesh = draw_mol(atom_points, atom_types, cpk_colors)
                    pl.add_mesh(comb_mesh, name=f"mol_{i:03d}", label="MAT_MOLECULE", scalars="RGB", rgb=True, smooth_shading=True)

                    # 2. ADDITIONAL MESHES (Orbitals, ESP, etc.)
                    match type:
                        case "mo":
                            if old_mo_coeffs is not None:
                                if isinstance(new_data.mo_coeff, (list, tuple)):
                                    fix_orbital_phase(new_data.mo_coeff[spin], old_mo_coeffs[spin])
                                else:
                                    if new_data.mo_coeff.shape == old_mo_coeffs.shape:
                                        fix_orbital_phase(new_data.mo_coeff, old_mo_coeffs)
                            old_mo_coeffs = np.copy(new_data.mo_coeff)
                            m1, m2 = mo_batch(new_data, orb_index=orb_index, spin_idx=spin, 
                                            iso_level=iso_level, nx=nx, ny=ny, nz=nz, padding=padding)
                            bdf_rec.add_dual_mesh(atom_points, atom_types, m1, m2)
                            pl.add_mesh(m1, name=f"orb_pos_{i:03d}", color=color_pos)
                            pl.add_mesh(m2, name=f"orb_neg_{i:03d}", color=color_neg)
                            pl.add_mesh(pv.PolyData([0.0, 0.0, 0.0]), name=f"esp{i:03d}")

                        case "esp":
                            esp_mesh, active_scalar = draw_esp_molden(new_data, iso_val=iso_level,
                                                                    nx=nx, ny=ny, nz=nz, padding=padding)
                            bdf_rec.add_scalar_mesh(atom_points, atom_types, esp_mesh, scalar_name=active_scalar)
                            esp_mesh.set_active_scalars(active_scalar)
                            pl.add_mesh(esp_mesh, name=f"esp_{i:03d}", scalars=active_scalar, 
                                        cmap=cmap, clim=[v_min_final, v_max_final], opacity=trans)

                        case "spin":
                            m1, m2 = draw_spin(new_data, iso_val=iso_level, nx=nx, ny=ny, nz=nz, padding=padding)
                            bdf_rec.add_dual_mesh(atom_points, atom_types, m1, m2)
                            pl.add_mesh(m1, name=f"spin_pos_{i:03d}", color=color_pos)
                            pl.add_mesh(m2, name=f"spin_neg_{i:03d}", color=color_neg)
                            pl.add_mesh(pv.PolyData([0.0, 0.0, 0.0]), name=f"esp{i:03d}")

                        case "spin-m":
                            sm_mesh, active_scalar = draw_spin_mapped(new_data, iso_val=iso_level, 
                                                                    nx=nx, ny=ny, nz=nz, padding=padding)
                            bdf_rec.add_scalar_mesh(atom_points, atom_types, sm_mesh, scalar_name=active_scalar)
                            sm_mesh.set_active_scalars(active_scalar)
                            pl.add_mesh(sm_mesh, name=f"spin-m_{i:03d}", scalars=active_scalar, 
                                        cmap=cmap, clim=[v_min_final, v_max_final], opacity=trans)

                # 4. EXPORT
                output_path = f"{o_file}.glb"
                pl.export_gltf(output_path)
                pl.close()
                pl.deep_clean()
                print(f"\nDone! One-file GLB written to {output_path}")

                # 5. SCRIPT GENERATION
                try:
                    match type:
                        case "mo" | "spin":
                            generate_blender_script_one(output_path) 
                        case "esp" | "spin-m":
                            generate_blender_script_esp_one(output_path)
                    print(f"Setup and Animate Blender-Script written: {o_file}_setup.py")
                except Exception as e:
                    print(f"Error writing Setup Script: {e}")

        else:
            print(f"❌ invalid output mode: '{output_mode}', enter 'pov', 'bld' or 'bld-one' ")

        # write BDF
        bdf_rec.save(o_file)

if __name__ == '__main__':
    # filter for -B Flag directly from sys.argv, 
    # before it reaches the Argument-Parser 
    if "-B" in sys.argv:
        sys.argv.remove("-B")

    # =====================================================================
    # FLEXIBLE PARAMETER FILE INJECTION (Universal Extension Support)
    # =====================================================================
    # This interceptor catches ANY parameter input file format passed as the 
    # last argument, as long as it exists and is not a molecular trajectory/log.

    molecular_extensions = {'.xyz', '.bxyz', '.fxyz', '.log', '.out', '.molden', '.fchk', '.bdf'}
    value_flags = {'-p', '--type', '-o', '--o_file', '-n', '--obj_name', '-l', '--iso_level',
                   '--padding', '-c', '--cmap', '-i', '--orb_index', '-s', '--spin',
                   '-v', '--v_max', '-M', '--o_mode', '-g', '--nics_grid', '--zmat_pts',
                   '--nics_pts', '-t', '--nics_type', '--scale', '--bq_sym', '--qc_target'}
    new_argv = [sys.argv[0]]
    skip_next = False

    for arg in sys.argv[1:]:
        if skip_next:
            new_argv.append(arg)
            skip_next = False
            continue

        if arg in value_flags:
            new_argv.append(arg)
            skip_next = True
            continue

        ext = os.path.splitext(arg)[1].lower()
        is_number = arg.lstrip('-+').replace('.', '', 1).isdigit()

        if not arg.startswith('-') and not is_number and ext != "" and ext not in molecular_extensions:
            if not os.path.exists(arg):
                print(f"❌ Error reading custom configuration file '{arg}': file not found!")
                sys.exit(1)
            print(f"ℹ️ Injected configuration framework from input file: '{arg}'")
            with open(arg, 'r', encoding='utf-8') as f:
                for line in f:
                    clean_line = line.split('#', 1)[0].strip()
                    if clean_line:
                        new_argv.extend(shlex.split(clean_line))
        else:
            new_argv.append(arg)


    sys.argv = new_argv
    main()

"""
=====================================================================
ORBVISTA BATCH PIPELINE: HIGH-THROUGHPUT NICS TRAJECTORY WORKFLOW
=====================================================================

This specialized workflow automates the generation, computation, and 
downstream visualization of Nucleus-Independent Chemical Shift (NICS) 
tensors and isosurfaces along geometric reaction pathways (e.g., IRC 
trajectories or optimization scans).

---------------------------------------------------------------------
PHASE 1: INPUT GENERATION & JOB SUBMISSION (--type nics-inp)
---------------------------------------------------------------------
1. Trajectory Parsing:
   OrbVista reads a multi-geometry coordinate file (.xyz). The parser 
   dynamically detects the trajectory length via type/shape inspection.
2. Smart Bq Grid Placement (--nics_grid):
   For each individual step along the pathway, OrbVista mathematically 
   projects a spatial distribution of ghost dummy atoms (Bq):
   - 'plane'     : Defined interactively via 3 selected atom indices.
                    Creates a rectangular grid on the plane.
                    (User input nics_pts: n_x * n_y, requires nics_atoms)
   - 'radial'    : Radial grid on a plane governed by radii and point densities.
                    The underlying plane is also defined via 3 selected atom indices.
                    (User input nics_pts: n_radii * n_pts_per_radius, requires nics_atoms)
   - 'ellipsoid' : Computed from the system's principal inertial axes.
                    (User input nics_pts: total points using the first value)
   - 'iso'       : Placed directly onto an electronic density boundary 
                   (requires pre-calculated MOLDEN/FCHK wavefunctions).
                   (User input nics_pts: total points using the first value)
3. Cluster Input Generation:
   Instead of a single cluttered file, OrbVista outputs a sequential series 
   of numbered single-point input files (e.g., step_000.inp, step_001.inp) 
   tailored to the target engine (--qc_target: ORCA, NWChem, or PySCF).
4. Automation Shell Scripting:
   Generates a 'bash.sh' loop script and a queue submit file (e.g. screen 
   queue handler) to process all calculations completely in parallel.

=====================================================================
ORBVISTA BATCH PIPELINE: TRAJECTORY TO MOLDEN CONVERSION (xyz2molden)
=====================================================================
[Automated Wavefunction & Property Trace Framework - Mode: xyz2molden]

Goal: Automate the generation of wavefunctions (.molden) and formatted 
checkpoint data (.fchk) directly from a raw structural reaction coordinate 
trajectory (.xyz) across different quantum chemistry (QC) backends.

---------------------------------------------------------------------
THE ARCHITECTURAL DUAL-MODE SYMMETRIC ENGINE:
---------------------------------------------------------------------
To prevent code duplication, the backend utilizes the core generation 
templates (create_template_[engine]) in dynamic mode execution ('molden'). 
The script mapping behaves symmetrically to the NICS-input branch but alters 
the computation pipeline to dump analytical molecular property spaces:

1. Input Trajectory Integrity Guard:
   - Evaluates the extension array against valid coordinate formats (.xyz, .bxyz, .fxyz).
   - Safeguards input parameters by validating the target quantum chemistry backend 
     (--qc_target: ORCA, NWChem, PySCF).

2. Context-Aware File Management:
   - Default Option: If no custom --o_file is passed, the blueprint script uses the 
     original filename as a running baseline to preserve file continuity.
   - User Option: If a custom output name is provided, a structural reference XYZ file 
     is cleanly compiled via export_xyz().

3. Backend Engine Routing & Shell Execution Framework:
   The pipeline dynamically sets up tailored execution files per engine target:
   
   - ORCA PATHWAY:
     Generates an intermediate script that handles sequential single points. 
     Post-SCF completion, it injects native 'orca_2mkl' binary calls to 
     transform the raw engine wavefunctions, automatically renaming and 
     organizing the output files into structured '.molden' steps.
     
   - NWCHEM PATHWAY:
     Sets up workspace structures ('calc' and 'scr' directories). Injects the 
     explicit 'property' input blocks requesting 'moldenfile' and 'molden_norm none'. 
     The resulting bash script includes automatic extraction handlers to move the 
     finished .molden outputs out of the local scratch clusters into the execution root.
     
   - PYSCF / PSI4 HYBRID PATHWAY (The Python Alternative):
     To preserve optimal execution performance, the python target utilizes a dual 
     approach. While NICS shielding tensors run on the PySCF framework, the 
     'xyz2molden' branch seamlessly switches to the rapid native C++ engine of 
     Psi4. The compiled template automatically establishes a tracking loop, 
     cycling through coordinates frame-by-frame using a reading guess, and outputs 
     synchronized production-ready .molden and .fchk file arrays.

Status: Fully integrated. The generated '_split.py' blueprint files provide 
maximum structural flexibility, allowing computational chemists to fine-tune 
methods, memory management, and parallel core distributions before mass execution.
=====================================================================

---------------------------------------------------------------------
PHASE 2: DATA INGESTION & COMPRESSION (--type nics-out)
---------------------------------------------------------------------
1. Initial Log Parsing:
   Once the cluster computations finish, OrbVista batch-parses the raw 
   quantum chemistry log outputs (.out, .log).
2. The Critical Data Bottleneck Issue:
   Due to the dense grid sampling (e.g., 300 Bq points over 150 IRC steps), 
   the combined text log files quickly accumulate to dozens of Gigabytes (10-30 GB), 
   leading to massive I/O overhead and parsing delays.
3. Binary Compaction via BatchMol Datafile (*.bdf):
   Upon the very first successful parsing run, OrbVista extracts only the 
   essential physical matrices (Cartesian coordinates + NICS isotropic/tensor values) 
   and immediately dumps them into a highly compressed binary file:
   -> [basename].bdf (OrbVista BatchMol Datafile)
4. Storage Hygiene:
   The user can safely archive or completely delete the original multi-gigabyte 
   quantum chemistry logs. The compact *.bdf file shrinks storage requirements 
   by >99% (down to a few Megabytes) while preserving full structural fidelity.

---------------------------------------------------------------------
PHASE 3: HIGH-SPEED RE-RENDERING & RE-EXPORT
---------------------------------------------------------------------
1. Rapid Loading:
   Subsequent visualization sessions directly target the *.bdf file. The binary 
   arrays are loaded directly into NumPy structures within milliseconds.
2. Downstream Flexibilty:
   Users can immediately re-render the 3D PyVista canvas, alter colormaps (--cmap), 
   adjust tensor scaling, or export alternative production-ready render files 
   (POV-Ray *.inc, Blender Multi-File *.glb) without ever needing to re-parse 
   the original massive log data.
=====================================================================
"""

"""
=====================================================================
ORBVISTA MANUAL: ADVANCED ORBITAL POST-PROCESSING & COLOR MANAGEMENT
=====================================================================

To keep the Command Line Interface (CLI) clean and efficient, OrbVista 
utilizes standardized default colors for orbital phases (#F60505 for positive, 
#5207F3 for negative). Custom visual styling is dynamically shifted to downstream 
rendering platforms via automated structural frameworks:

A) BLENDER WORKFLOW (*.glb + *_import_and_animate.py):
   The accompanying Python automation script automatically links all sequential 
   orbital meshes across all animation frames to a central 'Master Object'. 
   - Modifying the material, roughness, or color of the Master Object 
     instantly propagates changes across the entire animation trajectory.
   - Eliminates the need to manually adjust individual frame layers.

B) POV-RAY WORKFLOW (*.inc):
   Every generated scene file contains a clearly documented 'Header Section'.
   - Users can alter the exact RGB phase vectors directly at the top of the file.
   - Includes a curated selection of pre-defined material finishes (e.g., Matte, 
     High-Gloss Metallic, Translucent Glass) that can be unlocked by simple 
     comment toggles before rendering the final publication-ready image.
=====================================================================


=====================================================================
ORBVISTA MANUAL: SCALEBAR LIMITS (-v / --v_max) SYNTAX
=====================================================================
The color mapping scale for ESP, Spin-Density, and NICS fields supports
both quick symmetric boundaries and highly customizable asymmetric ranges.

SYNTAX RULES:
1. Symmetric Limits (Shortcut):
   Provide a single integer or float without any quotes. The engine 
   automatically expands this to a range from [-X to +X].
   Example:
     python batch.py irc.bdf --type nics-out -v 12
     --> Resulting scale bar range: -12.0 to +12.0 ppm

2. Asymmetric Limits (Custom Range):
   To enforce independent minimum and maximum color boundaries, you MUST
   wrap the pair of numbers in quotes (" "). This protects the whitespace 
   from premature shell tokenization.
   Example:
     python batch.py irc.bdf --type nics-out -v "-10 1"
     --> Resulting scale bar range: -10.0 to +1.0 ppm
=====================================================================
"""

# ==============================================================================
# WORKFLOW: TRAJECTORY-INVARIANT BQ RECONSTRUCTION (--nics_grid bq_zmat)
# ==============================================================================
# 1. Parameter Parsing & Validation:
#    - Reads '--zmat_pts' as a list of 6-element lists:
#      [[ref_r, ref_theta, ref_phi, r, theta, phi], ...]
#    - Uses ast.literal_eval() to safely parse the list and validates that all
#      reference indices are 0-based integers (>= 0) and distances are positive.
#
# 2. Frame-by-Frame Cartesian Reconstruction (gen_bq_from_zmat):
#    - Iterates over every geometry frame in the input trajectory (.xyz).
#    - For each Bq definition, extracts the current 3D positions of the three
#      anchor atoms in local Z-matrix order: [ref_phi, ref_theta, ref_r].
#    - Builds a temporary 4-atom MOPAC Z-matrix (3 anchors + 1 Bq with 1-based
#      local references 3, 2, 1) and converts it back to Cartesian coordinates
#      via zmatrix_to_cartesian() anchored to all three reference points.
#    - Appends the reconstructed Bq coordinates (Z = 0) to the frame's atom arrays
#      before generating quantum chemistry input files (NWChem, ORCA, PySCF).
# ==============================================================================
