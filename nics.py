import pyvista as pv
import numpy as np
import os
from scipy.interpolate import Rbf
from scipy.spatial import cKDTree
import math

SYMBOL_TO_Z = {
    'H': 1, 'He': 2, 'Li': 3, 'Be': 4, 'B': 5, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'Ne': 10,
    'Na': 11, 'Mg': 12, 'Al': 13, 'Si': 14, 'P': 15, 'S': 16, 'Cl': 17, 'Ar': 18,
    'K': 19, 'Ca': 20, 'Sc': 21, 'Ti': 22, 'V': 23, 'Cr': 24, 'Mn': 25, 'Fe': 26,
    'Co': 27, 'Ni': 28, 'Cu': 29, 'Zn': 30, 'Ga': 31, 'Ge': 32, 'As': 33, 'Se': 34,
    'Br': 35, 'Kr': 36, 'Rb': 37, 'Sr': 38, 'Y': 39, 'Zr': 40, 'Nb': 41, 'Mo': 42,
    'Tc': 43, 'Ru': 44, 'Rh': 45, 'Pd': 46, 'Ag': 47, 'Cd': 48, 'In': 49, 'Sn': 50,
    'Sb': 51, 'Te': 52, 'I': 53, 'Xe': 54, 'Cs': 55, 'Ba': 56, 'La': 57, 'Ce': 58,
    'Pr': 59, 'Nd': 60, 'Pm': 61, 'Sm': 62, 'Eu': 63, 'Gd': 64, 'Tb': 65, 'Dy': 66,
    'Ho': 67, 'Er': 68, 'Tm': 69, 'Yb': 70, 'Lu': 71, 'Hf': 72, 'Ta': 73, 'W': 74,
    'Re': 75, 'Os': 76, 'Ir': 77, 'Pt': 78, 'Au': 79, 'Hg': 80, 'Tl': 81, 'Pb': 82,
    'Bi': 83, 'Po': 84, 'At': 85, 'Rn': 86, 'Fr': 87, 'Ra': 88, 'Ac': 89, 'Th': 90,
    'Pa': 91, 'U': 92, 'Np': 93, 'Pu': 94, 'Am': 95, 'Cm': 96, 'Bk': 97, 'Cf': 98,
    'Es': 99, 'Fm': 100, 'Md': 101, 'No': 102, 'Lr': 103, 'Rf': 104, 'Db': 105,
    'Sg': 106, 'Bh': 107, 'Hs': 108, 'Mt': 109, 'Ds': 110, 'Rg': 111, 'Cn': 112,
    'Nh': 113, 'Fl': 114, 'Mc': 115, 'Lv': 116, 'Ts': 117, 'Og': 118
}
Z_TO_SYMBOL = {v: k for k, v in SYMBOL_TO_Z.items()}

# rectangular or radial NICS grid generation for 3 selected atoms
def gen_bounding_plane(coords, n_x, n_y):
    # =====================================================================
    # 5. BUILD THE LOCAL 2D COORDINATE SYSTEM OF THE PLANE
    # =====================================================================
    
    p1, p2, p3 = coords[0], coords[1], coords[2]
    
    # 1. Define the first axis (U) along the line from P1 to P2
    u_vec = p2 - p1
    u_axis = u_vec / np.linalg.norm(u_vec)
    
    # 2. Calculate the normal (the plane's Z axis) using the cross product
    normal = np.cross(p2 - p1, p3 - p1)
    normal_axis = normal / np.linalg.norm(normal)
    
    # 3. The second axis (V) is perpendicular to U and the normal
    v_axis = np.cross(normal_axis, u_axis)
    
    # =====================================================================
    # 6. MIN/MAX PROJECTION: Project the three points into the 2D system
    # =====================================================================
    # Use P1 as the local origin (0, 0) of the plane
    local_u = [0.0, np.dot(p2 - p1, u_axis), np.dot(p3 - p1, u_axis)]
    local_v = [0.0, np.dot(p2 - p1, v_axis), np.dot(p3 - p1, v_axis)]
    
    # Get the exact minimum and maximum bounds of the three points in the 2D system
    min_u, max_u = min(local_u), max(local_u)
    min_v, max_v = min(local_v), max(local_v)
    
    # =====================================================================
    # 7. GENERATE THE REGULAR RECTANGULAR GRID IN 2D SPACE
    # =====================================================================
    
    u_vals = np.linspace(min_u, max_u, n_x)
    v_vals = np.linspace(min_v, max_v, n_y)
    
    # Build a meshgrid for the flat 2D matrix
    U, V = np.meshgrid(u_vals, v_vals)
    
    # =====================================================================
    # 8. TRANSFORM THE POINTS BACK INTO GLOBAL 3D SPACE
    # =====================================================================
    # Convert each 2D grid point back into actual XYZ coordinates
    grid_x = p1[0] + U * u_axis[0] + V * v_axis[0]
    grid_y = p1[1] + U * u_axis[1] + V * v_axis[1]
    grid_z = p1[2] + U * u_axis[2] + V * v_axis[2]
    
    # Build a PyVista StructuredGrid from the XYZ matrices.
    # It behaves visually like a pv.Plane but is custom-built.
    preview_plane_mesh = pv.StructuredGrid(grid_x, grid_y, grid_z)

    return preview_plane_mesh

def generate_radial_nics_points(center, normal, max_radius=3.0, rings=5, points_per_ring=12):
    """
    Generates a circular point grid in space, aligned with the ring plane
    defined by the center and normal vector.
    """

    # 1. Create two perpendicular vectors within the plane
    # Choose an arbitrary vector that is not parallel to the normal
    random_vec = np.array([1.0, 0.0, 0.0]) if abs(normal[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    # The cross product provides the first tangent vector in the plane
    u = np.cross(normal, random_vec)
    u /= np.linalg.norm(u)
    # Create the second perpendicular vector in the plane
    v = np.cross(normal, u)

    radial_points = []

    # 2. The center itself is the first point
    radial_points.append(center)

    # 3. Iterate over the rings with increasing radius
    for r_idx in range(1, rings + 1):
        # Distribute the radii evenly from near zero to max_radius
        radius = (r_idx / rings) * max_radius

        # Distribute points around this ring (angles from 0 to 2*pi)
        for p_idx in range(points_per_ring):
            angle = (p_idx / points_per_ring) * 2 * np.pi

            # Punkt in der lokalen Ebene berechnen
            local_point = center + radius * np.cos(angle) * u + radius * np.sin(angle) * v
            radial_points.append(local_point)

    return np.array(radial_points)

def gen_bq_coords(points, indices, n_x, n_y, padding = 0.0, mode = 'plane'):
    if mode == 'plane':
        # 1. Retrieve the exact 3 atom coordinates
        atom_pts = np.array([points[i] for i in indices])
        
        # 2. Calculate the centroid (center) of the triangle
        plane_center = np.mean(atom_pts, axis=0)
        
        # 3. Expand points outward from the center
        # A factor of 1.5 moves the points far enough beyond the atomic radii
        expansion_factor = 1.5
        
        expanded_pts = []
        for pt in atom_pts:
            # Vector from center to atom
            direction_vector = pt - plane_center
            # Move the point outward and add it to the list
            new_pt = plane_center + (direction_vector * expansion_factor)
            expanded_pts.append(new_pt)
        
        global_control_pts = np.array(expanded_pts)
        plane = gen_bounding_plane(global_control_pts, n_x, n_y)
        bq_coords = plane.points

        return bq_coords
    
    elif mode == 'radial':
        r_no = n_x
        b_p_r = n_y
        
        # 1. Retrieve the coordinates of the 3 selected atoms
        coords = [np.array(points[idx]) for idx in indices]
        # 2. Determine the center (centroid) efficiently with NumPy
        center = np.mean(coords, axis=0)
        # 3. Build the vectors (correction: v1 now correctly uses coords[0])
        v1, v2, v3 = coords[0], coords[1], coords[2]
        a = v2 - v1
        b = v2 - v3
        # 4. Cross product and normalization via NumPy (radically shortens the code)
        normal = np.cross(a, b)
        normal /= np.linalg.norm(normal)  # Normalizes the vector to length 1
        
        # =====================================================================
        # AUTOMATIC GEOMETRY DETECTION (intelligent size determination)
        # =====================================================================
        # retrieve all real atom coordinates (excluding Bqs) for the current step
        # Since clear_bq() runs above, data_.atom_points now contains only the real atoms.
        all_real_coords = np.array(points)
        
        # We calculate the actual 3D distance of each atom to the new plane center
        distances = np.linalg.norm(all_real_coords - center, axis=1)
        max_atom_distance = distances.max() if len(distances) > 0 else 3.0

        # Automatic radius handling
        r = max_atom_distance / 2 + padding

        bq_coords = generate_radial_nics_points(center, normal, 
                    max_radius=r, rings=r_no, points_per_ring=b_p_r)
        
        return bq_coords

# ellipsoidal NICS grid generation for arbitrary molecules
def cuboid(real_points, padding):
    """
    Calculates the oriented bounding box (OBB) along the principal inertia axes,
    the principal axes, and the ellipsoid.
    """
    # 1. Determine the geometric center
    center = np.mean(real_points, axis=0)
    
    # 2. Shift the points to the origin for the principal-axis transformation (PCA)
    shifted_points = real_points - center
    
    # 3. Calculate the covariance matrix and determine the eigenvectors (principal axes)
    # The columns of 'eigenvectors' are the molecule's actual 3D direction vectors.
    cov_matrix = np.cov(shifted_points, rowvar=False)
    _, eigenvectors = np.linalg.eigh(cov_matrix)
    
    # 4. Project the points into the local principal-axis coordinate system
    local_points = shifted_points @ eigenvectors
    
    # Get the minimum and maximum values in the local system
    min_l = local_points.min(axis=0)
    max_l = local_points.max(axis=0)
    
    # Calculate the semi-axes (a, b, c) in the local system and add the padding
    a = ((max_l[0] - min_l[0]) / 2.0) + padding
    b = ((max_l[1] - min_l[1]) / 2.0) + padding
    c = ((max_l[2] - min_l[2]) / 2.0) + padding
    
    # Determine the exact center of the oriented box.
    # It may differ slightly from the centroid for asymmetric structures.
    local_center = (min_l + max_l) / 2.0
    box_center = center + local_center @ eigenvectors.T

    # Build a 4x4 transformation matrix to rotate and translate the box into global space
    transform_matrix = np.eye(4)
    transform_matrix[:3, :3] = eigenvectors  # Rotation along the principal axes
    transform_matrix[:3, 3] = box_center     # Translation to the box center
    return a, b, c, transform_matrix, eigenvectors, box_center

def draw_nics_shell_geometry(real_points, N=40, padding=1.5):
    """
    Calculates the oriented bounding box (OBB) along the principal inertia axes,
    the principal axes, and the ellipsoid.
    """
    a, b, c, transform_matrix, _, _ = cuboid(real_points, padding)

    # === THE DEFINITIVE PYVISTA ELLIPSOID CONVERSION =========================
    # Verified Formula from hardware data: Bq = res^2 - 3*res + 4
    # Solving for res via pq-formula yields the perfect inverse:
    # res = (3 + sqrt(4 * N - 7)) / 2
    # =================================================================
    if N > 4:
        # Mathematisch exakte Auflösung berechnen und kaufmännisch runden
        res = int(np.round((3.0 + np.sqrt(4.0 * N - 7.0)) / 2.0))
    else:
        res = 3  # Absolutes Minimum für das Mesh
        
    # Sicherheitsgrenze nach unten (unter 2 stürzt PyVista ab)
    res = max(2, res)
    
    # =====================================================================
    # COMPONENT 1: The transparent, correctly rotated PyVista ellipsoid
    # =====================================================================
    # IMPORTANT: Create the ellipsoid at the origin (0, 0, 0) first
    ellipsoid_mesh = pv.ParametricEllipsoid(
        xradius=a, 
        yradius=b, 
        zradius=c, 
        center=[0.0, 0.0, 0.0],
        u_res=res,  
        v_res=res
    )
    
    # Apply the rotation to align the ellipsoid with the principal axes
    ellipsoid_mesh.transform(transform_matrix, inplace=True)

    bq_coords = ellipsoid_mesh.points
 
    return bq_coords 

# iso-surface NICS grid generation for arbitrary molecules
def generate_iso_surface_nics_points(iso_mesh, n_points=150):
        """
        Projects homogeneous Fibonacci sphere vectors onto the computed real 
        electron density iso-surface to find the exact XYZ coordinates for Bq atoms.
        """

        # 2. Calculate the center of the molecule as the ray origin
        # We use the center of mass/bounds of the iso-surface mesh
        center = np.array(iso_mesh.center)

        # 3. Generate perfectly uniform direction vectors using a Fibonacci Sphere algorithm
        # This prevents any clustering effects at the molecular poles
        vectors = []
        phi = np.pi * (np.sqrt(5.0) - 1.0)  # Golden angle in radians

        for i in range(n_points):
            y = 1.0 - (i / float(n_points - 1)) * 2.0  # y goes from 1 to -1
            radius = np.sqrt(1.0 - y * y)              # Radius at y

            theta = phi * i  # Golden angle increment

            x = np.cos(theta) * radius
            z = np.sin(theta) * radius

            vectors.append([x, y, z])
            
        vectors = np.array(vectors)

        # 4. Ray-Tracing: Intersect each vector with the real quantum chemical surface
        bq_points = []
        max_distance = 50.0  # Large bounding radius for the ray calculation

        for vec in vectors:
            # Define a ray starting far outside, passing through the surface to the center
            stop_point = center + vec * max_distance
            start_point = center  # Ray shoots from the inside out

            # PyVista's high-performance hardware-accelerated ray tracer
            intersection_points, _ = iso_mesh.ray_trace(start_point, stop_point)

            if len(intersection_points) > 0:
                # We take the first intersection point where the ray breaks through the shell
                bq_points.append(intersection_points[0])
            else:
                # Fallback: If a highly irregular surface has a fold, find the nearest vertex
                # to prevent losing points on very complex structures
                closest_point_id = iso_mesh.find_closest_point(center + vec * 3.0)
                bq_points.append(iso_mesh.points[closest_point_id])

        nics_bq_points = np.array(bq_points)

        return nics_bq_points

#### xyz Export and NICS / Molden Input Generation
def export_xyz(data_, path, bq_sym):
    n_steps = len(data_.atom_types)
    n_atoms = len(data_.atom_types[0])
    with open(path, 'w') as f:
        for j in range(n_steps):
            f.write(f"{n_atoms}\n")
            energy = 0.0
            f.write(f"Energy: {energy:16.10f}\n")
            for i in range(n_atoms):
                atom_coord = data_.atom_points[j][i]
                at_num = data_.atom_types[j][i]
                symbol = Z_TO_SYMBOL.get(at_num, bq_sym)
                f.write(f"{symbol:2} {atom_coord[0]:12.8f} {atom_coord[1]:12.8f} {atom_coord[2]:12.8f}\n")

def create_template_orca(xyz_path, ver_no, mode='nics', bq_sym='He:'):
    """
    Creates a pre-configured ORCA Python script (_split.py) in the same directory
    as the exported XYZ file for further batch processing.
    """
    if not xyz_path:
        return

    work_dir = os.path.dirname(xyz_path)
    xyz_filename = os.path.basename(xyz_path)

    script_name = os.path.join(work_dir, f"{os.path.splitext(xyz_filename)[0]}_split.py")

    nics_block = ""
    molden_block_1 = ""
    molden_block_2 = ""
    if mode == 'nics':
        nics_block = f"%eprnmr\n  Nuclei = all {bq_sym.strip(':')} {{{{ shift }}}}\nend\n"
        
    elif mode == 'molden':
        molden_block_1 ="""ORCA_2MKL = "/usr/local/orca_6_1_0/orca_2mkl" """
        molden_block_2 = f"""
            w.write(f"{{ORCA_2MKL}} {{label}} -molden && \\\\\\n")
            w.write(f"mv {{label}}.molden.input {{label}}.molden && \\\\\\n")
"""

    template_content = f"""# --- CONFIGURATION: ADJUST BEFORE RUNNING ---
##### created by BatchMol {ver_no} (C) 2026 by Dr. Tobias Schulz
##### This Python Script will create a series of ORCA NICS Input files from 
##### a given IRC Trajectory along with a "run_{os.path.splitext(xyz_filename)[0]}_batch.sh" script
### Edit method, basis set, etc. here
charge =''  # e.g. '0'	
mult ='' 	# e.g. '1'		
basis =''   # e.g. 'def2-SVP'
method =''  # e.g. 'HF', 'B3LYP', 'PBE0' or other XC
mem = '2000'
nproc = '8'
### adapt to your specific environment
ORCA_EXE = "/usr/local/orca_6_1_0/orca"
{molden_block_1}
# pre-configured by BatchMol
inp_file = '{xyz_filename}' 	

import os, sys

def run_split():
    with open(inp_file, 'r') as f:
        lines = f.readlines()
    try:
        num_atoms = int(lines[0].strip())
    except:
        print("Error: Invalid XYZ format.")
        return
    block_size = num_atoms + 2
    steps = len(lines) // block_size
    base = os.path.splitext(inp_file)[0]
    wrapper_name = f"run_{{base}}_batch.sh"
    with open(wrapper_name, 'w') as w:
        w.write("#!/bin/bash\\n\\n")
        for i in range(steps):
            label = f"{{base}}_{{i:03d}}"
            inp = f"{{label}}.inp"
            out = f"{{label}}.out"
            xyz_list = lines[i*block_size + 2 : (i+1)*block_size]
            xyz_body = "".join(xyz_list).rstrip()
            body = f\"\"\"! {{method}} {{basis}}

%maxcore {{mem}}
%pal nprocs {{nproc}} end

* xyz {{charge}} {{mult}}
{{xyz_body}}
*
{nics_block}
\"\"\"
            #write input file
            with open(inp, 'w') as f_inp:
                f_inp.writelines(body)
			# Commands for shell script
            w.write(f"{{ORCA_EXE}} {{inp}} > {{out}} 2>&1 && \\\\\\n")
            {molden_block_2}
            w.write(f"echo 'Frame {{i:03d}} finished.'\\n\\n")
    os.chmod(wrapper_name, 0o755)
    print(f"Done. Created {{steps}} inputs and shell script: {{wrapper_name}}")	

if __name__ == "__main__": 
    missing = [name for name, val in [("Charge", charge), ("Mult", mult), ("Basis", basis), ("Method", method)] if not str(val)]
    if missing:
        print(f"Error: Input missing: {{', '.join(missing)}}")
        sys.exit()
    run_split()
"""
    with open(script_name, 'w', encoding='utf-8') as f:
        f.write(template_content)
    return script_name

def create_template_nwchem(xyz_path, ver_no, mode='nics', bq_sym='bqH'):
    """
    Creates a pre-configured NWChem Python script (_split.py) in the same directory
    as the exported XYZ file for further batch processing.
    """
    if not xyz_path:
        return

    work_dir = os.path.dirname(xyz_path) or "."
    xyz_filename = os.path.basename(xyz_path)
    script_name = os.path.join(work_dir, f"{os.path.splitext(xyz_filename)[0]}_split.py")

    # Dynamic string blocks evaluated AT GENERATION TIME inside BatchMol
    header_comment = "create a series of NWChem NICS Input files" if mode == 'nics' else "create a series of NWChem Wavefunction Input files"
    
    # Structural blocks that change completely between NICS and Molden
    basis_definition_logic = ""
    property_tasks_block = ""
    shell_move_command = ""
    nics_block = ""
    if mode == 'nics':
        # Injects the runtime scanner code block into the generated script.
        # This code will run LATER inside the _split.py execution loop frame-by-frame.
        basis_definition_logic = f"""            # --- RUNTIME DYNAMIC BASIS SCANNER FOR BQ ATOMS ---
            found_elements = set()
            for line in xyz_list:
                tokens = line.strip().split()
                if tokens:
                    sym = tokens[0]
                    if sym != '{bq_sym}':
                        found_elements.add(sym)
            
            element_basis_lines = []
            for element in sorted(found_elements):
                element_basis_lines.append(f"  {{element}} library {{basis}}")
            full_element_basis_text = "\\n".join(element_basis_lines)

            basis_block = f\"\"\"basis
{{full_element_basis_text}}
  {bq_sym} s
            100000.0   0.0000001
end\"\"\""""
        nics_block = "set geom:dont_verify .true."
        property_tasks_block = """
{basis_block}

{method_type}
{method_details}
end

task {method_type} energy ignore

property
 shielding
 print low
end

task {method_type} property ignore"""

    elif mode == 'molden':
        basis_definition_logic = """            basis_block = f\"\"\"basis
 * library {basis}
end\"\"\""""

        property_tasks_block = """{basis_block}

{method_type}
{method_details}
end

task {method_type} energy ignore

property
 moldenfile
 molden_norm none
end

task {method_type} property ignore"""
        
        # Shell routine to move the files out of the scratch dir
        shell_move_command = f"""w.write(f"mv ./{{work_dir}}/{{base}}_{{i:03d}}.molden ./ 2>/dev/null && \\\\\\n")"""

    template_content = f"""# --- CONFIGURATION: ADJUST BEFORE RUNNING ---
##### created by BatchMol {ver_no} (C) 2026 by Dr. Tobias Schulz
##### This Python Script will {header_comment} from 
##### a given IRC Trajectory along with a "run_{os.path.splitext(xyz_filename)[0]}_batch.sh" script
### Edit method, basis set, etc. here
charge = ''	# e.g. '0'	
mult = '' # e.g. 'mult 1' for dft or 'singlet' for scf		
basis = '' # e.g. '6-31G'
method_type = '' # or 'scf' or 'dft'
dft_method = '' # e.g. 'xc b3lyp'
method_details = f\"\"\"
 {{dft_method}}
 {{mult}}   
\"\"\"
### directories will be created by the "run_{os.path.splitext(xyz_filename)[0]}_batch.sh" script
work_dir = 'calc'
scr_dir = 'scr'
### adapt to your specific environment
nw_cmd = 'mpiexec -np 8 nwchem'
# pre-configured by BatchMol
inp_file = '{xyz_filename}'	

import os, sys 

def run_split():
    with open(inp_file, 'r') as f:
        lines = f.readlines()
    try:
        num_atoms = int(lines[0].strip())
    except:
        print("Error: Invalid XYZ format.")
        return
    
    block_size = num_atoms + 2
    steps = len(lines) // block_size
    base = os.path.splitext(inp_file)[0]
    
    wrapper_name = f"run_{{base}}_batch.sh"
    with open(wrapper_name, 'w') as w:
        w.write("#!/bin/bash\\n\\n")
        w.write(f"mkdir -p ./{{work_dir}}\\n\\n")
        w.write(f"mkdir -p ./{{scr_dir}}\\n\\n")
        for i in range(steps):
            xyz_list = lines[i*block_size + 2 : (i+1)*block_size]
            xyz_body = "".join(xyz_list).rstrip()
            
{basis_definition_logic}

            body = f\"\"\"Title {{base}}_{{i:03d}}
echo
start {{base}}_{{i:03d}} 

memory 10000 mb

permanent_dir ./{{work_dir}}
scratch_dir   ./{{scr_dir}}

charge {{charge}}
{nics_block}
geometry units angstroms noautoz
{{xyz_body}} 
end

{property_tasks_block} 
\"\"\"
            inp = f"{{base}}_{{i:03d}}.nw"
            out = f"{{base}}_{{i:03d}}.out"
            with open(inp, 'w') as f_inp:
                f_inp.writelines(body)
            
            w.write(f"{{nw_cmd}} {{inp}} > {{out}} 2>&1 && \\\\\\n" )
            {shell_move_command}            
            w.write(f"echo 'Frame {{i:03d}} finished.'\\n\\n")
    os.chmod(wrapper_name, 0o755)
    print(f"Done. Created {{steps}} inputs and shell script: {{wrapper_name}}")	

if __name__ == "__main__":
    missing = [name for name, val in [("Charge", charge), ("Basis", basis), ("Method", method_type)] if not str(val)]
    if missing:
        print(f"Error: Input missing: {{', '.join(missing)}}")
        sys.exit()
    run_split()
"""
    with open(script_name, 'w', encoding='utf-8') as f:
        f.write(template_content)
    return script_name

def create_template_pyscf(xyz_path, ver_no, mode='nics', bq_sym='GHOST:He'):
    """
    Creates a pre-configured Python script (_split.py) in the same directory
    as the exported XYZ file for further batch processing.
    Dynamically generates either a sequential PySCF-NICS script block or a Psi4-Wavefunction trace.
    """
    if not xyz_path:
        return

    work_dir = os.path.dirname(xyz_path) or "."
    xyz_filename = os.path.basename(xyz_path)
    script_name = os.path.join(work_dir, f"{os.path.splitext(xyz_filename)[0]}_split.py")

    header_comment = ""
    config_section = ""
    runtime_imports = ""
    runtime_logic = ""

    if mode == 'nics':
        header_comment = "run a PySCF NICS single point calculation via GIAO-NMR shielding tensors"
        
        config_section = """ref = ''     # e.g. 'RHF', 'UHF', 'RKS', 'UKS'
method = ''  # e.g. 'hf', 'b3lyp', 'pbe0' (use lowercase for PySCF functionals)"""

        runtime_imports = """import os, sys, time
import numpy as np
import pyscf
from pyscf import gto, scf, dft, lib
import pyscf.prop.nmr as nmr"""

        # Injects your exact dynamic geometry line scanner and PySCF execution engine
        # safely into the loop structure of the generated file.
        runtime_logic = f"""    mult_int = int(mult)
    method_upper = method.upper().strip()
    is_hf = method_upper in {{'HF', 'UHF', 'ROHF'}}
    
    # Pre-select PySCF specific method formatting strings
    if is_hf:
        pyscf_module = "scf"
        if method_upper == 'UHF': pyscf_method = "UHF"
        elif method_upper == 'ROHF': pyscf_method = "ROHF"
        else: pyscf_method = "RHF" if mult_int == 1 else "UHF"
        xc_setting = ""
    else:
        pyscf_module = "dft"
        pyscf_method = "RKS" if mult_int == 1 else "UKS"
        xc_setting = f'mf.xc = "{{method_upper}}"'

    for i in range(steps):
        start_time = time.time()
        xyz_list = lines[i*block_size + 2 : (i+1)*block_size]
        
        # --- RUNTIME GEOMETRY PRE-FILTER: SEPARATE REAL ATOMS AND GHOST BQ CENTERS ---
        real_atom_lines = []
        bq_points = []
        
        for line in xyz_list:
            line_strip = line.strip()
            if not line_strip: continue
            parts = line_strip.split()
            if len(parts) >= 4:
                if parts[0] == '{bq_sym}':
                    try:
                        xyz = [float(parts[1]), float(parts[2]), float(parts[3])]
                        bq_points.append(xyz)
                    except ValueError: pass
                else:
                    real_atom_lines.append(line_strip)

        indented_xyz = "".join([f"    {{line}}\\n" for line in real_atom_lines])
        indented_bq = ""
        for bq in bq_points:
            indented_bq += f"    {bq_sym}  {{bq[0]:14.8f}} {{bq[1]:14.8f}} {{bq[2]:14.8f}}\\n"
            
        n_bq_len = len(bq_points)
        pyridine_with_pyscf_ghosts = f"{{indented_xyz}}{{indented_bq}}"

        # Initialize the native PySCF molecule structure
        mol = gto.Mole()
        mol.atom = pyridine_with_pyscf_ghosts
        mol.basis = basis  # PySCF dynamically drops 'Ghost' strings during assignment
        mol.charge = int(charge)
        mol.spin = mult_int - 1  # 2S format conversion
        mol.unit = "Angstrom"
        mol.verbose = 4
        mol.build()

        # Fire Electronic Structure Engine
        mf = getattr(getattr(pyscf, pyscf_module), pyscf_method)(mol)
        if xc_setting:
            exec(xc_setting)
        mf.kernel()

        # Launch the GIAO-NMR property extractor
        nmr_obj = getattr(nmr, pyscf_method)(mf)
        nmr_obj.cphf = False  # Bypasses sensitive iterative steps for absolute batch stability
        all_shielding_tensors = nmr_obj.kernel()

        total_atoms = len(mol._atom)
        ghost_indices = list(range(total_atoms - n_bq_len, total_atoms))

        # Write output log for the current trajectory framework frame
        out_name = f"{{base}}_{{i:03d}}.log"
        with open(out_name, 'w') as f_out:
            f_out.write(f"PySCF NICS Calculation Summary - Frame {{i:03d}}\\n")
            f_out.write(f"Total shielding tensor (ppm):\\n")
            
            # Print elements and coordinates for parsing symmetry
            points = mol.atom_coords() * 0.529177249
            types = [mol.atom_symbol(idx) for idx in range(mol.natm)]
            
            f_out.write("\\n####   Molecule Geometry #########################\\n")
            for idx in range(len(points)):
                f_out.write(f"{{types[idx]:8s}} {{points[idx][0]:14.8f}} {{points[idx][1]:14.8f}} {{points[idx][2]:14.8f}}\\n")
            
            f_out.write("\\n####   NICS Results ##############################\\n")
            for idx, atom_idx in enumerate(ghost_indices):
                tensor = all_shielding_tensors[atom_idx]
                isotropic_shielding = np.trace(tensor) / 3.0
                nics_value = -isotropic_shielding
                bq_pos = points[atom_idx]

                f_out.write(f"\\nBq Point {{idx}} (Ghost Atom at Index {{atom_idx}}) at Angstrom [{{bq_pos[0]:.4f}}, {{bq_pos[1]:.4f}}, {{bq_pos[2]:.4f}}]:\\n")
                f_out.write(f"  --> Full 3x3 GIAO Tensor Matrix (ppm):\\n{{str(tensor)}}\\n")
                f_out.write(f"  --> Isotropic Shielding (sigma): {{isotropic_shielding:10.4f}} ppm\\n")
                f_out.write(f"  --> NATIVE NICS VALUE:           {{nics_value:10.4f}} ppm\\n")
                
        duration = time.time() - start_time
        print(f"Done. Frame {{i:03d}} completed in {{duration:.2f}} s. Log saved to {{out_name}}")"""

    elif mode == 'molden':
        header_comment = "run a Psi4 single point calculation to produce .molden and .fchk data files"
        
        config_section = """ref = ''     # e.g. 'rhf', 'rks', 'uhf', 'uks'
method = ''  # e.g. 'scf', 'pbe0', 'b3lyp'"""

        runtime_imports = """import os, sys
import psi4"""

        runtime_logic = """    psi4.set_memory(mem)
    psi4.core.set_num_threads(nproc)
    
    psi4.set_options({
         'basis': basis,
         'scf_type': 'df',
         'reference': ref,  
         'g_convergence': 'gau_tight',
         'guess': 'read'
    })
    
    initial = "".join(lines[2 : block_size])
    mol = psi4.geometry(f\"\"\"
		{charge} {mult}
		{initial}
		units angstrom
		no_reorient
		no_com
		\"\"\")
	
    last_wfn = None

    for i in range(steps):
        xyz_list = lines[i*block_size + 2 : (i+1)*block_size]
        xyz_body = "".join(xyz_list)
        temp_mol = psi4.geometry(f"units angstrom\\n{xyz_body}")
        mol.set_geometry(temp_mol.geometry())
        
        if last_wfn is not None:
            energy, wfn = psi4.energy(method, molecule=mol, return_wfn=True, restart_wfn=last_wfn)
        else:
            energy, wfn = psi4.energy(method, molecule=mol, return_wfn=True)
        last_wfn = wfn
		
        psi4.fchk(wfn, f'{base}_{i:03d}.fchk')
        psi4.molden(wfn, f'{base}_{i:03d}.molden')
        psi4.core.clean()
    print(f"Done. Processed {steps} frames successfully via Psi4.")"""

    template_content = f"""# --- CONFIGURATION: ADJUST BEFORE RUNNING ---
##### created by BatchMol {ver_no} (C) 2026 by Dr. Tobias Schulz
##### This Python Script will {header_comment}
##### for each point on a given IRC Trajectory.
### Edit method, basis set, etc. here
charge = ''    # e.g. '0'
mult = ''      # e.g. '1'
basis = ''     # e.g. 'cc-pVDZ'
{config_section}
mem = '4000mb'
nproc = 8
# pre-configured by BatchMol
xyz_input = '{xyz_filename}' 

{runtime_imports}

def run_split():
    with open(xyz_input, 'r') as f:
        lines = f.readlines()

    try:
        num_atoms = int(lines[0].strip())
    except: 
        print("Error: Invalid XYZ format.")
        return
	
    block_size = num_atoms + 2
    steps = len(lines) // block_size
    base = os.path.splitext(xyz_input)[0]

{runtime_logic}
	
if __name__ == "__main__":
    missing = [name for name, val in [("Charge", charge), ("Mult", mult), ("Basis", basis), ("Method", method)] if not str(val)]
    if missing:
        print(f"Error: Input missing: {{', '.join(missing)}}")
        sys.exit()
        
    # 1. Activate Parallelization
    lib.num_threads(nproc)
    print(f"PySCF Engine initialized with {{lib.num_threads()}} OpenMP threads.")

    run_split()
"""
    with open(script_name, 'w', encoding='utf-8') as f:
        f.write(template_content)
    return script_name

#### NICS Plot
def get_normal_for_point(i, global_control_pts):
    """
    Calculates the exact global normal vector of the flat slicing plane
    from the three extended control points. Safe against NaN values.
    """
    p1, p2, p3 = global_control_pts[0], global_control_pts[1], global_control_pts[2]
    v1 = p2 - p1
    v2 = p3 - p1
    
    normal = np.cross(v1, v2)
    norm = np.linalg.norm(normal)
    if norm < 1e-8:
        # Failsafe for coincident points, using the global Z axis
        return np.array([0.0, 0.0, 1.0])
        
    return normal / norm

def get_ellipsoid_normal_for_point(i, nics_points, center, halbachsen):
    """
    Calculates the exact local surface normal vector
    for point i on a curved ellipsoid surface.
    Safe against points at the molecular center.
    """
    point = nics_points[i]
    a, b, c = halbachsen
    
    # Mathematical gradient of the ellipsoid surface
    nx = 2 * (point[0] - center[0]) / (a ** 2)
    ny = 2 * (point[1] - center[1]) / (b ** 2)
    nz = 2 * (point[2] - center[2]) / (c ** 2)
    
    n_i = np.array([nx, ny, nz])
    
    # --- CORRECTION: NUMERICAL SAFETY NET ---
    norm = np.linalg.norm(n_i)
    if norm < 1e-7:
        # Failsafe: If the point is at the center, use the global Z axis
        # to prevent NaN values and keep the loop running.
        return np.array([0.0, 0.0, 1.0])
        
    return n_i / norm

def reconstruct_rbf_surface(nics_points, grid_resolution=40):
    """
    Reconstructs a perfectly smooth, organic surface from scattered NICS points
    using a 3D Radial Basis Function (RBF) distance field with explicit
    inner and outer boundary constraints to prevent surface blowing up.
    """

    # 1. Determine the geometric center of the point cloud
    center = nics_points.mean(axis=0)
    
    # 2. Prepare the RBF training data lists
    x_train = []
    y_train = []
    z_train = []
    d_train = []
    
    # CONDITION A: Real surface points get a value of 0.0
    for pt in nics_points:
        x_train.append(pt[0])
        y_train.append(pt[1])
        z_train.append(pt[2])
        d_train.append(0.0)
        
        # CONDITION B: Inject an outer ghost shell (Exterior Constraints)
        # calculate the vector from center to the surface point and push it outwards
        vec = pt - center
        norm = np.linalg.norm(vec)
        if norm > 0.001:
            # Push outwards by a safe shell distance of 0.8 Angstrom
            outer_pt = pt + (vec / norm) * 0.8
            x_train.append(outer_pt[0])
            y_train.append(outer_pt[1])
            z_train.append(outer_pt[2])
            d_train.append(1.0) # Outer space must strictly be positive!

    # CONDITION C: Inside anchor - Center point gets a value of -1.0
    x_train.append(center[0])
    y_train.append(center[1])
    z_train.append(center[2])
    d_train.append(-1.0)
    
    # 3. Initialize the 3D RBF Interpolator
    # 'linear' with a small smooth anchor is extremely stable against edge oscillations
    rbf_3d = Rbf(
        x_train, y_train, z_train, d_train,
        function='linear',
        smooth=1e-2
    )
    
    # 4. Create a clean, uniform 3D bounding box (ImageData) around the points
    mins = nics_points.min(axis=0) - 1.5
    maxs = nics_points.max(axis=0) + 1.5
    
    grid_x = np.linspace(mins[0], maxs[0], grid_resolution)
    grid_y = np.linspace(mins[1], maxs[1], grid_resolution)
    grid_z = np.linspace(mins[2], maxs[2], grid_resolution)
    
    X, Y, Z = np.meshgrid(grid_x, grid_y, grid_z, indexing='ij')
    
    # 5. Evaluate the RBF function on the entire 3D grid space
    flat_X = X.ravel()
    flat_Y = Y.ravel()
    flat_Z = Z.ravel()
    
    interpolated_field = rbf_3d(flat_X, flat_Y, flat_Z)
    
    # 6. Build the PyVista ImageData context
    grid = pv.ImageData()
    grid.dimensions = (grid_resolution, grid_resolution, grid_resolution)
    grid.spacing = (
        (maxs[0] - mins[0]) / (grid_resolution - 1),
        (maxs[1] - mins[1]) / (grid_resolution - 1),
        (maxs[2] - mins[2]) / (grid_resolution - 1)
    )
    grid.origin = mins
    grid.point_data["distance_field"] = interpolated_field.reshape(X.shape, order='F').ravel(order='C')
    
    # 7. Extract the isosurface precisely at 0.0 (where our real Bq points live!)
    smooth_surface = grid.contour([0.0], scalars="distance_field")
    
    return smooth_surface

# alternative surface interpolation method
def reconstruct_deformed_ellipsoid(nics_points, u_res=30, v_res=30):
    """
    Constructs a parametric ellipsoid and organically deforms its vertices
    to precisely morph into the shape of the scattered NICS points cloud.
    """
    # 1. Base Ellipsoid Definition (Your existing code)
    center = nics_points.mean(axis=0)
    a = np.abs(nics_points[:, 0] - center[0]).max()
    b = np.abs(nics_points[:, 1] - center[1]).max()
    c = np.abs(nics_points[:, 2] - center[2]).max()

    ellipsoid = pv.ParametricEllipsoid(
        xradius=a, yradius=b, zradius=c,
        center=center,
        u_res=u_res, v_res=v_res
    )
    
    # 2. Extract vertices for manipulation
    ellipsoid_pts = np.array(ellipsoid.points)
    
    # 3. Use an ultra-fast cKDTree to map spatial distances
    # This allows us to pull or push the ellipsoid shell towards the nearest real Bq point!
    tree = cKDTree(nics_points)
    
    # Find the single closest real Bq point for each high-res ellipsoid vertex
    distances, indices = tree.query(ellipsoid_pts)
    closest_bq_pts = nics_points[indices]
    
    # 4. Deform the mesh vertices smoothly
    # We calculate the vector from the molecule center to the ellipsoid vertex
    radial_vectors = ellipsoid_pts - center
    radial_lengths = np.linalg.norm(radial_vectors, axis=1, keepdims=True)
    
    # Prevent division by zero if a vertex lands exactly on the center
    radial_lengths[radial_lengths == 0] = 1.0
    radial_normals = radial_vectors / radial_lengths
    
    # Project the nearest true Bq position onto the radial vector 
    # to find the exact target shell radius at this spatial angle!
    target_vectors = closest_bq_pts - center
    target_radii = np.einsum('ij,ij->i', target_vectors, radial_normals)
    
    # Apply a gentle Gaussian distance blend (soft morphing) to keep it perfectly smooth
    # and prevent jagged spikes if points are scattered unevenly.
    blend_factor = np.exp(-distances**2 / (2 * 0.8**2))
    
    # Interpolate the new deformed coordinates
    deformed_radii = (1.0 - blend_factor) * radial_lengths.flatten() + blend_factor * target_radii
    deformed_pts = center + radial_normals * deformed_radii[:, None]
    
    # 5. Push the modified coordinates back into the PyVista container
    ellipsoid.points = deformed_pts
    
    # 6. Apply final light smoothing to iron out any micro-kinks from the morphing
    fine_plane = ellipsoid.clean().triangulate().smooth(n_iter=30, relaxation_factor=0.05)
    
    return fine_plane

def plot_nics_data(types, points, surface, modus, nics_tensor, nics_data):
    # All atoms loaded in the first step
    all_types = types
    all_points = points

    # Prepare lists for the indices
    real_indices = []
    nics_indices = []

    # Iterate over all atoms
    for i in range(len(all_types)):
        if str(all_types[i]) == '0': # 'Bq'
            nics_indices.append(i)
        else:
            real_indices.append(i)

    # 2. Build the coordinate arrays using the identified indices
    real_points = np.array([all_points[idx] for idx in real_indices])
    real_types = [all_types[idx] for idx in real_indices]
    nics_points = np.array([all_points[idx] for idx in nics_indices])

    if surface in ['plane', 'radial']:
        # 1. Determine the exact geometric center
        center = nics_points.mean(axis=0)
        
        # =====================================================================
        # RIGID TRACKING VIA FULL COVARIANCE ANALYSIS (PCA)
        # =====================================================================
        centered_pts = nics_points - center
        cov_matrix = np.cov(centered_pts, rowvar=False)
        eigenvalues, eigenvectors = np.linalg.eigh(cov_matrix)
        
        # eigenvectors[:, 0] is the perfect normal vector (smallest variance)
        # eigenvectors[:, 2] is the longest main extension axis of the real points
        normal = eigenvectors[:, 0]
        u_vector = eigenvectors[:, 2]
        
        # Symmetrically construct the third orthogonal helper vector via cross product
        v_vector = np.cross(normal, u_vector)
        
        # =====================================================================
        # SPACE-INDEPENDENT SIZE CALCULATION
        # =====================================================================
        distances_to_center = np.linalg.norm(nics_points - center, axis=1)
        max_radius = distances_to_center.max() if len(distances_to_center) > 0 else 3.0
        safe_size = 1.8 * max_radius
        
        # 2. Create a standard baseline flat plane centered at the origin
        # pointing strictly upwards along the global Z-axis [0, 0, 1]
        fine_plane = pv.Plane(
            center=(0, 0, 0),
            direction=(0, 0, 1),
            i_size=safe_size,   
            j_size=safe_size,
            i_resolution=150,
            j_resolution=150
        )
        
        # =====================================================================
        # TRANSFORMS MATRIX COUPLING (LOCK INTERNAL ROTATION TO REAL AXES)
        # =====================================================================
        # construct a transformation matrix that maps the global Z-plane
        # exactly onto the true PCA coordinate matrix framework [u_vector, v_vector, normal]
        transformation_matrix = np.eye(4)
        transformation_matrix[0:3, 0] = u_vector  # Map local X to real row axis
        transformation_matrix[0:3, 1] = v_vector  # Map local Y to real column axis
        transformation_matrix[0:3, 2] = normal    # Map local Z to real normal axis
        transformation_matrix[0:3, 3] = center    # Inject the spatial translation shift
        
        # Apply the transformation matrix directly to the mesh points in-place
        fine_plane.transform(transformation_matrix, inplace=True)

    elif surface == 'ellipsoid': 
        # Determine the semi-axes for the high-resolution visualization ellipsoid
        center = nics_points.mean(axis=0)
        a = np.abs(nics_points[:, 0] - center[0]).max()
        b = np.abs(nics_points[:, 1] - center[1]).max()
        c = np.abs(nics_points[:, 2] - center[2]).max()

        fine_plane = pv.ParametricEllipsoid(
            xradius=a, yradius=b, zradius=c,
            center=center,
            u_res=100, v_res=100
        )

    elif surface == 'iso': 
        fine_plane = reconstruct_rbf_surface(nics_points, grid_resolution=30)

    # --- VISUALIZATION ---
    if modus == 'zz':
        # Use the vector projection parser
        scalar_title = "NICS_zz (ppm)"
        # Calculate values individually for each point during plotting
        nics_data = []
        visual_objects = []

         # Pre-compute structural surface normals if we are mapping onto the real reconstructed shell
        if surface == 'iso':
            # This extracts the exact physical orthogonal vector for every vertex point!
            mesh_with_normals = fine_plane.compute_normals(cell_normals=False, point_normals=True)
            surface_normals = mesh_with_normals.point_data["Normals"]

        for i, tensor in enumerate(nics_tensor):
            # n_i is the normal vector specific to point i.
            # It is the same for all points on a flat plane.
            # For an ellipsoid, it is the local surface vector at the point.

            if surface in ['plane', 'radial']:
                n_i = get_normal_for_point(i, nics_points) 
            elif surface == 'ellipsoid':
                n_i = get_ellipsoid_normal_for_point(i,nics_points,center,[a,b,c] )
            elif surface == 'iso':
                # === NEW: Use the true geometric surface normal of the reconstructed mesh ===
                # We find the closest vertex on the high-res mesh to our original Bq point
                closest_id = fine_plane.find_closest_point(nics_points[i])
                n_i = -1*surface_normals[closest_id]

            # === Visual Check - plot Normals as arrows ===
            arrow_mesh = pv.Arrow(
                start=nics_points[i], 
                direction=n_i, 
                scale=0.4, 
                tip_radius=0.04, 
                shaft_radius=0.015
            )
        
            # save arrow objects as Tupel
            visual_objects.append((arrow_mesh, "nics_zz_normal"))
                
            sigma_zz = np.dot(n_i.T, np.dot(tensor, n_i))
            nics_data.append(-sigma_zz)

    elif modus == 'iso':
        visual_objects = []
        # Use the isotropic parser
        scalar_title = "NICS_Isotropic (ppm)"

    nics_array = np.array(nics_data)

    # 1. Build the 3D interpolator using only the actual 3D spatial points.
    # The molecule's orientation does not matter; RBF learns the actual 3D function.
    rbf_3d = Rbf(
        nics_points[:, 0], # Actual X coordinates from the log file
        nics_points[:, 1], # Actual Y coordinates from the log file
        nics_points[:, 2], # Actual Z coordinates from the log file
        nics_array,        # NICS values
        function='gaussian',
        epsilon=0.5,
        smooth=1e-4
    )

    # 3. Evaluate the 3D function at every point on the PyVista plane
    # fine_plane.points contains the actual XYZ coordinates of all grid points
    grid_xyz = fine_plane.points

    interpolated_values = rbf_3d(grid_xyz[:, 0], grid_xyz[:, 1], grid_xyz[:, 2])

    # 4. Assign the values directly as scalars
    fine_plane[scalar_title] = interpolated_values

    return fine_plane, scalar_title, min(nics_array), max(nics_array), visual_objects

def plot_tensor(types, points, tensor_list, type='ellipsoid', scale=1.0):
    """
    Generates 3D PyVista ellipsoid meshes representing NICS shielding tensors
    at dummy (Bq) positions, colored by directional eigenvalue interpolation.
    """
    # Filter for dummy (Bq) ghost atoms
    nics_mask = np.array(types) <= 0
    nics_points = points[nics_mask]
    
    ellipsoid_mesh = []
    all_eigenvalues = []  # Collect all signed eigenvalues for global min/max scaling
    
    for i in range(len(nics_points)):
        center = nics_points[i]
        # Convert magnetic shielding tensor (sigma) to NICS convention (-sigma)
        T_raw = -1.0 * np.array(tensor_list[i])
        
        # 1. Symmetrize the tensor and compute eigenvalues and eigenvectors
        T_sym = 0.5 * (T_raw + T_raw.T)
        eigenval, eigenvec = np.linalg.eigh(T_sym)
        all_eigenvalues.extend(eigenval)
        
        # 2. Enforce a right-handed coordinate system to prevent mesh reflection
        if np.linalg.det(eigenvec) < 0:
            eigenvec[:, 0] *= -1

        # 3. Compute normalized, strictly positive semi-axes radii for geometry
        s = np.sum(np.abs(eigenval))
        if s < 1e-8:
            s = 1.0  # Guard against division by zero

        raw_ratios = np.abs(eigenval) / s
        damped_ratios = 0.25 + 0.75*(raw_ratios / np.max(raw_ratios))
        r_x, r_y, r_z = damped_ratios * scale

        if type == 'ellipsoid':

            # 4. Generate a standard ellipsoid centered at the local origin (0, 0, 0)
            ellipsoid = pv.ParametricEllipsoid(
                xradius=r_x, yradius=r_y, zradius=r_z,
                center=(0.0, 0.0, 0.0),
                u_res=40, v_res=40
            )

            # 5. Directional color interpolation (computed in local origin coordinates)
            pts = ellipsoid.points
            w_x = (pts[:, 0] / r_x) ** 2
            w_y = (pts[:, 1] / r_y) ** 2
            w_z = (pts[:, 2] / r_z) ** 2
            
            # Assign interpolated tensor scalar values to each surface vertex
            tensor_scalars = w_x * eigenval[0] + w_y * eigenval[1] + w_z * eigenval[2]
            ellipsoid.point_data["NICS_Tensor"] = tensor_scalars

        elif type == 'dumbbell':
            # 1. base dumbbell along the z-axis
            rod = pv.Cylinder(
                center=(0, 0, 0),      
                direction=(0, 0, 1),   
                radius=0.04,            
                height=2.0,            
                resolution=30          
            )
            sphere = pv.Sphere(radius=0.2, center=(0, 0, 0), theta_resolution=20, phi_resolution=20)
            base_dumbbell = rod + sphere.translate((0, 0, 1.0), inplace=False) + sphere.translate((0, 0, -1.0), inplace=False)

            # 2. Z-dumbbel (Eigenvalue 2)
            db_z = base_dumbbell.scale(r_z, inplace=False)
            db_z.point_data["NICS_Tensor"] = np.full(db_z.n_points, eigenval[2])

            # 3. Y-dumbbell (Eigenvalue 1) -> rotate 90° around X 
            db_y = base_dumbbell.rotate_x(90, inplace=False).scale(r_y, inplace=False)
            db_y.point_data["NICS_Tensor"] = np.full(db_y.n_points, eigenval[1])

            # 4. X-dumbbell (Eigenvalue 0) -> rotate 90° around Y
            db_x = base_dumbbell.rotate_y(90, inplace=False).scale(r_x, inplace=False)
            db_x.point_data["NICS_Tensor"] = np.full(db_x.n_points, eigenval[0])

            # 5. Merge all three dumbbell including their eigenvalue colors
            ellipsoid = db_x.merge([db_y, db_z])
            
        # 6. 4x4-Transformationsmatrix für Rotation (Eigenvektoren) und Verschiebung (Bq-Zentrum)
        T_mat = np.eye(4)
        T_mat[0:3, 0:3] = eigenvec
        T_mat[0:3, 3] = center
        
        ellipsoid.transform(T_mat, inplace=True)
        ellipsoid_mesh.append(ellipsoid)

    # Determine global min and max across all signed eigenvalues
    if all_eigenvalues:
        v_min = float(np.min(all_eigenvalues))
        v_max = float(np.max(all_eigenvalues))
    else:
        v_min, v_max = -15.0, 15.0

    return ellipsoid_mesh, v_min, v_max

#####################################################################
def gen_bq_from_zmat(atom_points, atom_types, parsed_zmat_pts):
    bq_coords_frame = []
    for entry in parsed_zmat_pts:
        ref_r = int(entry[0])
        ref_theta = int(entry[1])
        ref_phi = int(entry[2])
        r_val = float(entry[3])
        theta_val = float(entry[4])
        phi_val = float(entry[5])

        ref_indices = [ref_phi, ref_theta, ref_r]
        ref_coords = [atom_points[idx] for idx in ref_indices]

        xyz_lines = ["3", "Temp Z-Matrix"]
        for idx, c in zip(ref_indices, ref_coords):
            sym = Z_TO_SYMBOL.get(atom_types[idx], "C")
            xyz_lines.append(f"{sym} {c[0]:.8f} {c[1]:.8f} {c[2]:.8f}")

        temp_zmat_str = xyz_to_mopac_zmat("\n".join(xyz_lines))

        zmat_list = []
        for line in temp_zmat_str.splitlines()[3:]:
            tokens = line.split()
            if len(tokens) >= 10:
                zmat_list.append({
                    "sym": tokens[0],
                    "r": float(tokens[1]),
                    "theta": float(tokens[3]),
                    "phi": float(tokens[5]),
                    "ref_r": int(tokens[7]),
                    "ref_theta": int(tokens[8]),
                    "ref_phi": int(tokens[9])
                })

        zmat_list.append({
            "sym": "Bq",
            "r": r_val,
            "theta": theta_val,
            "phi": phi_val,
            "ref_r": 3,
            "ref_theta": 2,
            "ref_phi": 1
        })

        new_coords = zmatrix_to_cartesian(zmat_list, ref_coords[0], ref_coords[1], ref_coords[2])
        bq_coords_frame.append(new_coords[-1])

    return np.array(bq_coords_frame, dtype=float)

"""
        # Additional Pathway 'bq_zmat'

        from modules.output_parser import zmatrix_to_cartesian
        
        entry = self.nics_stack[keys[0]]
        
        # 1. Ankeratome in Z-Matrix-Reihenfolge (Atom 0 = ref_phi, Atom 1 = ref_theta, Atom 2 = ref_r)
        ref_indices = [int(entry['ref_phi']), int(entry['ref_theta']), int(entry['ref_r'])]
        ref_coords = [self.data_.atom_points[self.id][idx] for idx in ref_indices]
        
        # 2. Mini-XYZ-String inklusive Header (3 Zeilen) für xyz_to_mopac_zmat bauen
        xyz_lines = ["3", "Temp Z-Matrix"]
        for idx, c in zip(ref_indices, ref_coords):
            sym = Z_TO_SYMBOL.get(self.data_.atom_types[self.id][idx], "C")
            xyz_lines.append(f"{sym} {c[0]:.8f} {c[1]:.8f} {c[2]:.8f}")
        
        temp_zmat_str = xyz_to_mopac_zmat("\n".join(xyz_lines))
        
        # 3. Text-Z-Matrix in die benötigte Dictionary-Liste für zmatrix_to_cartesian parsen
        zmat_list = []
        for line in temp_zmat_str.splitlines()[3:]:
            tokens = line.split()
            if len(tokens) >= 10:
                zmat_list.append({
                    "sym": tokens[0],
                    "r": float(tokens[1]),
                    "theta": float(tokens[3]),
                    "phi": float(tokens[5]),
                    "ref_r": int(tokens[7]),
                    "ref_theta": int(tokens[8]),
                    "ref_phi": int(tokens[9])
                })
        # 4. Bq-Atom mit den lokalen 1-basierten Zeilen-Referenzen (3, 2, 1) anhängen
        zmat_list.append({
            "sym": "Bq",
            "r": float(entry['r']),
            "theta": float(entry['theta']),
            "phi": float(entry['phi']),
            "ref_r": 3,
            "ref_theta": 2,
            "ref_phi": 1
        })
        
        # 5. Koordinaten berechnen (nur das letzte Element [-1] ist der neue Bq-Punkt!)
        new_cart_coords = zmatrix_to_cartesian(zmat_list, ref_coords[0], ref_coords[1], ref_coords[2])
        print("Rekonstruiert:", new_cart_coords[-1])   
"""

#####
def zmatrix_to_cartesian(zmat_data, atom_0=None, atom_1=None, atom_2=None):
    """
    Converts a MOPAC Z-matrix to Cartesian coordinates in angstroms.
    Preserves the exact 3D spatial orientation using up to three anchor atoms.
    """
    n_atoms = len(zmat_data)
    cart_coords = np.zeros((n_atoms, 3))
    
    if n_atoms == 0:
        return cart_coords

    # === ATOM 1: ORIGIN ===
    if atom_0 is not None:
        cart_coords[0] = np.array(atom_0, dtype=float)
    else:
        cart_coords[0] = np.array([0.0, 0.0, 0.0])
        
    if n_atoms == 1:
        return cart_coords

    # === ATOM 2: Distance r2 along original atom_0 -> atom_1 vector ===
    r2 = zmat_data[1]["r"]
    if atom_1 is not None and atom_0 is not None:
        v_dir = np.array(atom_1, dtype=float) - np.array(atom_0, dtype=float)
        norm_v = np.linalg.norm(v_dir)
        v_dir_norm = v_dir / norm_v if norm_v > 1e-8 else np.array([1.0, 0.0, 0.0])
        cart_coords[1] = cart_coords[0] + r2 * v_dir_norm
    else:
        cart_coords[1] = cart_coords[0] + np.array([r2, 0.0, 0.0])
        
    if n_atoms == 2:
        return cart_coords

    # === ATOM 3: Spanned in the true 3D plane defined by atom_0, atom_1, and atom_2 ===
    r3 = zmat_data[2]["r"]
    theta3 = np.radians(zmat_data[2]["theta"])
    i_r3 = zmat_data[2]["ref_r"] - 1
    i_t3 = zmat_data[2]["ref_theta"] - 1
    
    cos_t3 = np.cos(theta3)
    sin_t3 = np.sin(theta3)
    
    v_ref = cart_coords[i_r3] - cart_coords[i_t3]
    u_ref = v_ref / np.linalg.norm(v_ref)

    if atom_2 is not None and atom_0 is not None:
        # Use fixed initial vector (atom_2 - atom_0) so changing r2 never tilts the plane
        v_orig3 = np.array(atom_2, dtype=float) - np.array(atom_0, dtype=float)
        v_perp = v_orig3 - np.dot(v_orig3, u_ref) * u_ref
        norm_perp = np.linalg.norm(v_perp)
        u_perpend = v_perp / norm_perp if norm_perp > 1e-8 else np.array([0.0, 1.0, 0.0])
    else:
        # Orthogonal unit vector to u_ref when no 3rd anchor is given
        helper = np.array([0.0, 1.0, 0.0]) if abs(u_ref[0]) < 0.9 else np.array([0.0, 0.0, 1.0])
        v_perp = helper - np.dot(helper, u_ref) * u_ref
        u_perpend = v_perp / np.linalg.norm(v_perp)
    
    cart_coords[2] = cart_coords[i_r3] - r3 * cos_t3 * u_ref + r3 * sin_t3 * u_perpend

    # === ATOM 4 to N: exact IUPAC/MOPAC handedness ===
    for i in range(3, n_atoms):
        atom = zmat_data[i]
        r = atom["r"]
        theta = np.radians(atom["theta"])
        phi = np.radians(atom["phi"])
        
        i_r = atom["ref_r"] - 1
        i_t = atom["ref_theta"] - 1
        i_p = atom["ref_phi"] - 1
        
        p_r = cart_coords[i_r]
        p_t = cart_coords[i_t]
        p_p = cart_coords[i_p]
        
        v_tr = p_r - p_t
        u_x = v_tr / np.linalg.norm(v_tr)
        
        v_pt = p_t - p_p
        u_pt = v_pt / np.linalg.norm(v_pt)
        
        cross_p = np.cross(u_pt, u_x)
        norm_cross = np.linalg.norm(cross_p)
        if norm_cross < 1e-7:
            u_z = np.array([0.0, 0.0, 1.0])
        else:
            u_z = cross_p / norm_cross
            
        u_y = np.cross(u_z, u_x)
        
        # lokal coordinates with adapted sign for z_loc (no mirroring)
        x_loc = r * np.cos(np.pi - theta)
        y_loc = r * np.sin(np.pi - theta) * np.cos(phi)
        z_loc = -r * np.sin(np.pi - theta) * np.sin(phi)
        
        cart_coords[i] = p_r + x_loc * u_x + y_loc * u_y + z_loc * u_z

    return cart_coords

#####
def berechne_abstand(p1, p2):
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(p1, p2)))

def berechne_winkel(p1, p2, p3):
    # Angle p1-p2-p3 with vertex at p2
    v1 = [a - b for a, b in zip(p1, p2)]
    v2 = [a - b for a, b in zip(p3, p2)]
    dot = sum(a * b for a, b in zip(v1, v2))
    mag1 = math.sqrt(sum(a**2 for a in v1))
    mag2 = math.sqrt(sum(a**2 for a in v2))
    if mag1 * mag2 == 0: return 0.0
    cos_theta = max(-1.0, min(1.0, dot / (mag1 * mag2)))
    return math.degrees(math.acos(cos_theta))

def berechne_dieder(p1, p2, p3, p4):
    # Dihedral angle between the planes p1-p2-p3 and p2-p3-p4
    b1 = [b - a for a, b in zip(p1, p2)]
    b2 = [b - a for a, b in zip(p2, p3)]
    b3 = [b - a for a, b in zip(p3, p4)]
    
    mag_b2 = math.sqrt(sum(x**2 for x in b2))
    if mag_b2 == 0: return 0.0
    
    # Cross products for the normal vectors
    n1 = [b1[1]*b2[2] - b1[2]*b2[1], b1[2]*b2[0] - b1[0]*b2[2], b1[0]*b2[1] - b1[1]*b2[0]]
    n2 = [b2[1]*b3[2] - b2[2]*b3[1], b2[2]*b3[0] - b2[0]*b3[2], b2[0]*b3[1] - b2[1]*b3[0]]
    
    m1 = math.sqrt(sum(x**2 for x in n1))
    m2 = math.sqrt(sum(x**2 for x in n2))
    if m1 == 0 or m2 == 0: return 0.0
    
    n1 = [x/m1 for x in n1]
    n2 = [x/m2 for x in n2]
    
    dot = sum(a * b for a, b in zip(n1, n2))
    cos_phi = max(-1.0, min(1.0, dot))
    phi = math.degrees(math.acos(cos_phi))
    
    # Determine the sign
    b2_n = [x/mag_b2 for x in b2]
    cx = n1[1]*b2_n[2] - n1[2]*b2_n[1]
    cy = n1[2]*b2_n[0] - n1[0]*b2_n[2]
    cz = n1[0]*b2_n[1] - n1[1]*b2_n[0]
    
    if sum(a*b for a, b in zip([cx, cy, cz], n2)) < 0:
        phi = -phi
    return phi

def xyz_to_mopac_zmat(xyz_text, header=True):
    lines = [line.strip().split() for line in xyz_text.strip().split('\n') if line.strip()]
    
    # Skip the first two standard XYZ lines (atom count and comment)
    if header: atom_lines = lines[2:]
    else: atom_lines = lines
    
    atoms = []
    for tokens in atom_lines:
        if len(tokens) >= 4:
            atoms.append({
                'symbol': tokens[0],
                'pos': [float(tokens[1]), float(tokens[2]), float(tokens[3])]
            })
            
    # MOPAC header lines
    if header: zmat = [f"{len(atom_lines)}", "created with OrbVista", ""]
    else: zmat = []
    
    for i in range(len(atoms)):
        sym = atoms[i]['symbol']
        p = atoms[i]['pos']
        
        if i == 0:
            # First atom: element symbol only
            zmat.append(f"{sym:<2} {0:10.5f} {0:1d} {0:10.5f} {0:1d} {0:10.5f} {0:1d}  {0:4d} {0:4d} {0:4d}")
        elif i == 1:
            # Second atom: bond to atom 1 (index 1 in MOPAC)
            d = berechne_abstand(p, atoms[0]['pos'])
            zmat.append(f"{sym:<2} {d:10.5f} {1:1d} {0:10.5f} {0:1d} {0:10.5f} {0:1d}  {1:4d} {0:4d} {0:4d}")
        elif i == 2:
            # Third atom: bond to atom 2, angle to atom 1
            d = berechne_abstand(p, atoms[1]['pos'])
            a = berechne_winkel(p, atoms[1]['pos'], atoms[0]['pos'])
            zmat.append(f"{sym:<2} {d:10.5f} {1:1d} {a:10.5f} {1:1d} {0:10.5f} {0:1d}  {2:4d} {1:4d} {0:4d}")
        else:
            # From the fourth atom onward: bond to i, angle to i-1, dihedral to i-2
            d = berechne_abstand(p, atoms[i-1]['pos'])
            a = berechne_winkel(p, atoms[i-1]['pos'], atoms[i-2]['pos'])
            di = berechne_dieder(p, atoms[i-1]['pos'], atoms[i-2]['pos'], atoms[i-3]['pos'])
            zmat.append(f"{sym:<2} {d:10.5f} {1:1d} {a:10.5f} {1:1d} {di:10.5f} {1:1d}  {i:4d} {i-1:4d} {i-2:4d}")

    return "\n".join(zmat)


