# BatchMol

**BatchMol** is the automated high-throughput processing engine of the **OrbVista** suite, designed for 
the 3D analysis and visualization of quantum chemical reaction trajectories.  
It processes sequences of `.molden`, `.fchk`, or quantum chemistry log files (`.out` / `.log`) to 
track **molecular orbitals (with automatic phase stabilization), electrostatic potentials (ESP), 
spin densities, and 3D Nucleus-Independent Chemical Shift (NICS) fields and shielding tensors** as a 
reaction unfolds—providing a complete pipeline from IRC trajectories to publication-grade visualizations 
in **Blender**, **POV-Ray**, or the interactive **OrbVista BDF Player**.

---

## Workflow Overview

### General Workflow
* **Input:** Quantum chemistry output files (`.xyz`, `.out` / `.log`, `.molden` / `.fchk`, 
  or pre-compiled `.bdf`).
* **BatchMol:** Generates scene and checkpoint files for rendering engines (`.glb`, `.inc`, `.bdf`) 
  *(may require intermediate single-point / NMR QC calculations, e.g., for `xyz2molden` or `nics-inp`)*.
* **Rendering Software:** **Blender**, **POV-Ray**, or the **OrbVista BDF Player** 
  (which also provides direct `.mp4` video export).
* **Post-Processing:** Final video editing, annotation, or frame composition.

### 1. IRC Trajectory Preparation (`--type xyz2molden`)
* **Input:** Single multi-frame `.xyz` trajectory file  
* **Pipeline:** `trajectory.xyz` --> **[BatchMol]** --> `{o_file}_split.py` + `{o_file}.xyz` *(edit QC method & run split script)* 
--> `run_{o_file}_batch.sh` *(run QC jobs)* --> series of `.molden` / `.fchk` files.  
* *Tip:* Alternatively, **MolAlign** or **MolVista** can be used beforehand to combine and align multiple `.xyz` segments for complex multi-step mechanisms.

### 2. Electronic Properties (`--type esp` | `mo` | `spin` | `spin-m`)
* **Input:** Sequence of `.molden` / `.fchk` files **or** a pre-compiled `.bdf` checkpoint  
* **Pipeline:** `.molden` / `.fchk` / `.bdf` --> **[BatchMol]** --> `.glb` (Blender) or `.inc` (POV-Ray) 
scenes, plus optional `.bdf` binary checkpoints (`--bdf` / `--bdf_only`) for instant re-rendering or direct playback & `.mp4` 
export in the **OrbVista BDF Player**.

### 3. NICS Cluster Input Generation (`--type nics-inp`)
* **Geometric Grids (`--nics_grid ellipsoid` | `plane` | `radial` | `bq_zmat`):**  
  `trajectory.xyz` --> **[BatchMol]** --> `{o_file}_split.py` + `{o_file}.xyz` --> `run_{o_file}_batch.sh` 
  --> series of `.out` / `.log` NMR shielding calculations.
* **Density Isosurface Grid (`--nics_grid iso`):**  
  Sequence of `.molden` / `.fchk` files --> **[BatchMol]** --> `{o_file}_split.py` + `{o_file}.xyz` 
  --> `run_{o_file}_batch.sh` --> series of `.out` / `.log` NMR shielding calculations.

### 4. NICS Field & Tensor Visualization (`--type nics-out`)
* **Input:** Sequence of `.out` / `.log` files **or** a pre-compiled `.bdf` checkpoint  
* **Pipeline:** `.out` / `.log` / `.bdf` --> **[BatchMol]** --> 3D NICS surfaces (`iso`, `zz`) or 3D shielding tensors (`ellipsoid`, `dumbbell`) 
exported to `.glb` / `.inc` and automatically archived as a compact `.bdf` file for **OrbVista**.

---

## Key Features

* **Multiple Analysis Modes:** Visualize Molecular Orbitals (`mo`), Electrostatic Potential (`esp`), 
Spin Density (`spin`), Spin-Mapped Density (`spin-m`), NICS Isosurfaces/Planes (`nics-out`), 
and 3D Shielding Tensors (`ellipsoid`, `dumbbell`).
* **Compact Binary Checkpoints (`.bdf` Pipeline):**
  * Compiles multi-gigabyte quantum chemistry log or wavefunction series into lightweight `.bdf` binary files.
  * Enables instant re-runs (e.g., changing colormaps, `v_max` limits, or switching between POV-Ray 
  and Blender) without recomputing 3D grids.
  * Directly compatible with the **OrbVista BDF Player** for interactive PBR inspection and `.mp4` video export.
* **Flexible Configuration:** Pass options directly via CLI flags, inside a reusable parameter file (e.g., `params.txt`), or combine both.
* **High-End Rendering Exports:**
  * **Blender (`.glb`):** Export either a single combined `.glb` (`bld-one`) or a frame-by-frame `.glb` 
  series (`bld`), accompanied by an automated `{o_file}_setup.py` animation script and a 3D `{o_file}_scalebar.glb` 
  (for `esp`, `spin-m`, and `nics-out`).
  * **POV-Ray (`.inc`):** Exports indexed mesh arrays (`obj_name`) with a dedicated configuration header 
  for effortless customization of colors, transparency, and atom/bond radii.
* **Dynamic Scaling & Grid Control:** Automatic or custom symmetric/asymmetric scalebar limits (`-v`), 
plus full control over voxel resolution (`--n_pts`) and spatial padding (`--padding`).

### Supported Quantum Chemistry Packages (`--qc_target`)
* **ORCA:** Full support (wavefunction generation and NICS NMR shielding inputs/outputs).
* **NWChem:** Full support (wavefunction generation and NICS NMR shielding inputs/outputs).
* **Psi4:** Wavefunction / `.fchk` generation (`xyz2molden` — *NICS not supported*).
* **PySCF:** NICS NMR shielding calculations (`nics-inp` / `nics-out` — *complementary to Psi4*).
---

## Command Line Interface

```bash
python batch.py [OPTIONS] [FILES]... [PARAMS.TXT]
```

### Arguments
* `FILES`: Input files (e.g., `scan.*.molden`, `nics_*.out`, or `trajectory.bdf`). Supports shell wildcards.
* `PARAMS.TXT` *(optional)*: Plain-text parameter file containing CLI flags across multiple lines.

### Options

Options:
### Options

| Flag | Short | Default | Description |
| :--- | :--- | :--- | :--- |
| `--type` | `-p` | `"esp"` | Execution mode: `"mo"`, `"esp"`, `"spin"`, `"spin-m"`, `"nics-inp"`, `"nics-out"`, or `"xyz2molden"`. |
| `--o_file` | `-o` | `"output"` | Output base filename (appends `.inc`, `.glb`, `.bdf`, `.sh`, `.py`, `.xyz`). |
| `--obj_name` | `-n` | `"molecule"` | Object name prefix inside the generated POV-Ray / Blender output. |
| `--iso_level` | `-l` | `0.02` / `0.002` | Isosurface threshold (`0.02` for `mo`/`spin`, `0.002` for `esp`/`spin-m`/`nics` iso). |
| `--n_pts` | — | `50 50 50` | Number of 3D grid points (`nx ny nz`) for volumetric density/potential evaluation. |
| `--padding` | — | `4.0` | Spatial padding around the molecule in Ångström for 3D grid generation. |
| `--cmap` | `-c` | `"rainbow"` | Matplotlib colormap name for scalar-mapped surfaces and NICS representations. |
| `--orb_index` | `-i` | `0` | 0-based molecular orbital index for `--type mo`. |
| `--spin` | `-s` | `0` | Electron spin channel for open-shell systems (`0` = Alpha, `1` = Beta). |
| `--v_max` | `-v` | *auto* | Scalebar limits: one number sets symmetric bounds (`-X` to `+X`); two numbers set custom bounds (e.g., `-v "-5 15"`). |
| `--o_mode` | `-M` | `"pov"` | Output engine: `"pov"` (POV-Ray `.inc`), `"bld"` (Blender multi-`.glb`), or `"bld-one"` (single `.glb`). |
| `--nics_grid` | `-g` | — | Spatial distribution for Bq probes: `"ellipsoid"`, `"plane"`, `"radial"`, `"iso"`, or `"bq_zmat"`. |
| `--zmat_pts` | — | — | Z-matrix probe definitions for `"bq_zmat"`: `[[a1, a2, a3, dist, angle, dihedral], ...]`. |
| `--nics_atoms` | — | — | Three 0-based atom indices defining the reference plane for `"plane"` or `"radial"`. |
| `--nics_pts` | — | — | Bq grid density: two numbers for `"plane"`/`"radial"` (e.g., `"10 10"`), one number for `"ellipsoid"`/`"iso"` (e.g., `"150"`). |
| `--nics_type` | `-t` | `"iso"` | NICS visualization style: `"iso"`, `"zz"`, `"ellipsoid"`, or `"dumbbell"`. |
| `--scale` | — | — | Scaling factor for 3D NICS tensor representations (`"ellipsoid"` / `"dumbbell"`). |
| `--bq_sym` | — | *auto* | Custom dummy atom symbol (defaults automatically based on `--qc_target`). |
| `--qc_target` | — | `"orca"` | Target quantum chemistry package for input generation: `"orca"`, `"nwchem"`, `psi4`, or `"pyscf"`. |
| `--bdf` / `--no-bdf` | — | *auto* | Save extracted surfaces/tensors as a compact `.bdf` binary (enabled by default for `nics-out`, disabled otherwise). |
| `--bdf_only` | — | `False` | Compile only the `.bdf` binary checkpoint without rendering POV-Ray or Blender files (enables `--bdf`). |
| `--help` | — | — | Show the CLI help message and exit. |

## Project Structure

```text
.
├── batch.py               #  Main application entry point
├── nics.py                #  NICS Module 
├── requirements.txt        # Project dependencies
├── readme.txt              # this Documentation
├── CREDITS.txt             # Third party licenses
├── LICENSE                 # BatchMol License
├── /examples               # examples with Input/Output files
│   ├── ex1                 # ESP/MO: 1,5 H-Shift (But-2-en-imine)
│   ├── ex2                 # SpinDensity: Bromination of Propene
|   ├── ex3                 # NICS: 1,5 H-Shift (1,3-Pentadiene)

## Examples
### ⚠️ Configuration Note
The provided scripts (`*_split.py`, `run_*_batch.sh`, and the Blender setup scripts) contain 
system-specific paths and executable names. Please adjust these to match your local environment 
before running the examples:

* **Quantum Chemistry:** Ensure the executable paths/commands for `orca` (including `orca_2mkl` 
for `.molden` conversion), `nwchem`, or `psi4` are properly configured in your `*_split.py` and 
`run_*_batch.sh` scripts.
* **Blender:** Update any internal file paths inside the generated `*_setup.py` import scripts 
if your directory layout differs from the example folder.
* **File Permissions:** On Linux/macOS, make sure the generated batch script is executable 
before running it:
  ```bash
  chmod +x run_*_batch.sh
  ```


### Example 1: 1,5-Hydrogen Shift (But-2-en-1-imine to 1-Aminobutadiene) — B3LYP/6-31G [1]

1. **IRC Trajectory Setup (NWChem & MolAlign):**
   * Run a transition state optimization and IRC (`MEPGS`) calculation in NWChem (`ts.nw`), producing 
   backward and forward trajectories (`ts.irc.bxyz`, `ts.irc.fxyz`).
   * Combine and align both trajectory branches using **MolAlign**:
     ```bash
     molalign ts.irc.bxyz ts.irc.fxyz --xyz -f ts.irc --split nw
     ```
     *Output:* `ts.irc.xyz` and `ts_split.py`.
   * Add the quantum chemical method details to `ts_split.py` and execute it to generate 
   `run_ts.irc_batch.sh`. Running the batch script yields the sequence `ts.irc_*.molden`.

2. **HOMO Animation (via Parameter File `mo_param.txt`):**
   ```text
   # Run using a sequence of *.molden files
   --type mo         # Produces MO animation
   --o_file homo     # Output file: homo.inc
   --obj_name homo   # Molecule object prefix in homo.inc
   --orb_index 18    # HOMO index (counting from zero)
   --o_mode pov      # Writes POV-Ray output
   ```
   Execute BatchMol:
   ```bash
   python batch.py ts.irc_*.molden mo_param.txt
   ```
   *Output:* `homo.inc` 
   
   Rendering in POV-Ray[4]:
   (rendered via `homo.pov` / `homo.ini` to `homo*.png` and 
   combined with FFmpeg[5] into `homo.mp4`).

3. **ESP Animation (via Direct CLI Flags):**
   ```bash
   python batch.py ts.irc_*.molden -p esp -o esp -n esp -v "-0.069 0.053" -M pov
   ```
   *(Uses the default `"rainbow"` colormap and default 3D grid settings.)*  
   *Output:* `esp.inc` (rendered via `esp.pov` / `esp.ini` to `esp*.png` and 
   combined with FFmpeg into `esp.mp4`).

*Included example files:* `ts.nw`, `ts.irc.bxyz`, `ts.irc.fxyz`, `ts.irc.xyz`, `ts_split.py`, 
`mo_param.txt`, `homo.inc`, `homo.pov`, `homo.ini`, `homo.mp4`, `esp.inc`, `esp.pov`, `esp.ini`, `esp.mp4`.

[1] E. Aprà, D. Mejía-Rodríguez, et al., *"NWChem: Recent and Ongoing Developments"*, 
*J. Chem. Theory Comput.* **19**, 7077–7096 (2023). DOI: `10.1021/acs.jctc.3c00421`

### Example 2: Radical Bromination of Propene (First Step) — B3LYP/def2-SVP [2]

This example demonstrates the addition of a bromine radical to propene, highlighting 
the migration of spin density during C–Br bond formation using single-file Blender exports 
(`bld-one`).

1. **Trajectory Preparation & Reversing (MolAlign):**
   Since the initial IRC path from ORCA is oriented in the reverse direction, **MolAlign** 
   is used to flip the trajectory and prepare the batch split script:
   ```bash
   # -r 0: Reverse the first (and only) trajectory segment
   molalign ts1.irc_IRC_Full_trj.xyz --xyz --log -f radical --split orca -r 0
   ```
   *Output:* `radical.xyz`, `radical.log`, and `radical_split.py`.

2. **Batch Input Generation:**
   > ⚠️ **Configuration Required:** Before running `radical_split.py`, open the script and 
   verify:
   > * **DFT Method:** Set the desired level of theory (e.g., `B3LYP def2-SVP`).
   > * **Multiplicity:** Set the spin multiplicity for the radical system (`2` for a doublet).

   Generate and run the ORCA single-point batch:
   ```bash
   python radical_split.py
   chmod +x run_radical_batch.sh
   ./run_radical_batch.sh   # Generates the radical_*.molden series
   ```

3. **Volumetric Spin Mapping & Spin Density (BatchMol):**
   * **3a. Spin-Mapped Electron Density (`spin-m`):** Uses the diverging `PuOr` colormap 
   with a fixed symmetric scale (`-0.3` to `+0.3`) and archives a `.bdf` checkpoint:
     ```bash
     python batch.py radical_*.molden -o SPIN -n spin -p spin-m -v 0.3 -M bld-one -c PuOr --bdf
     ```
     *Output:* `SPIN.glb`, `SPIN_scalebar.glb`, `SPIN_setup.py`, and `SPIN.bdf`.

   * **3b. Pure Spin Density Isosurface (`spin`):**
     ```bash
     python batch.py radical_*.molden -o DENS -n dens -p spin -M bld-one --bdf
     ```
     *Output:* `DENS.glb`, `DENS_setup.py`, and `DENS.bdf`.

4. **Blender Setup & Headless Rendering [3]:**
   * Import `SPIN.glb` (or `DENS.glb`) into `movie_template.blend`.
   * Adjust surface shader settings (e.g., *Alpha* or *Emission*) inside `SPIN_setup.py` 
   before running the script *(for the mapped `SPIN.glb` only)*. 
   Delete any redundant `'Renderer Nodes'` in the outliner if present.
   * Use the `Trajectory_Control` empty to position the molecule and `Dummy_mol` to adjust 
   molecular material properties. For `SPIN.glb`, import and position `SPIN_scalebar.glb`.
   * Render the animation sequences headlessly and encode with FFmpeg:
     ```bash
     blender -b spin.blend -o //spin -a > log_spin.txt &
     blender -b dens.blend -o //dens -a > log_dens.txt &
     ```

*Included example files:* `ts1.irc.inp`, `ts1.opt.xyz`, `ts1.f.hess`, `ts1.f.gbw`, 
`ts1.irc_IRC_Full_trj.xyz`, `radical.xyz`, `radical.log`, `radical_split.py`, `SPIN.glb`, 
`SPIN_scalebar.glb`, `SPIN_setup.py`, `SPIN.bdf`, `spin.blend`, `spin.mp4`, `DENS.glb`, 
`DENS_setup.py`, `DENS.bdf`, `dens.blend`, `dens.mp4`.

[2] F. Neese, "Software update: the ORCA program system — Version 6.0", Wiley Interdiscip. Rev.: Comput. Mol. Sci., 
15, e70019 (2025). doi: 10.1002/wcms.70019.

### Example 3: 1,5-Hydrogen Shift in (Z)-1,3-Pentadiene — B3LYP/6-31G [1]

This example illustrates the emergence of a Hückel-aromatic 6-electron transition state 
during a sigmatropic 1,5-hydrogen shift using two complementary NICS representations: 
**3D shielding tensor dumbbells** (`bq_zmat`) and **NICS-mapped electron density isosurfaces** (`iso`).

1. **IRC Trajectory & Wavefunction Preparation (NWChem & MolAlign):**
   * Run a transition state optimization and IRC (`MEPGS`) calculation in NWChem (`ts.nw`), 
   producing backward and forward trajectories (`ts.irc.bxyz`, `ts.irc.fxyz`).
   * Combine and align both trajectory branches using **MolAlign**:
     ```bash
     molalign ts.irc.bxyz ts.irc.fxyz --xyz -f ts.irc --split nw
     ```
     *Output:* `ts.irc.xyz` and `ts_split.py`.
   * Add the quantum chemical method details to `ts_split.py` and run it to generate 
   `run_ts.irc_batch.sh`. Executing the batch script yields the sequence `ts.irc_*.molden` *(required for step 3 below)*.

---

#### 2a. 3D NICS Shielding Tensors (`--nics_grid bq_zmat` | `--nics_type dumbbell`)

1. **Probe Placement & Input Generation:**
   *(Works directly from the multi-frame `.xyz` trajectory without `.molden` files.)*
   * Open `ts.irc.xyz` in **OrbVista**, place three `Bq` dummy probes (e.g., at the ring center 
   and place above/below the plane) using the **Bq Position Helper**, and export the BatchMol 
   parameter file (`bq_zmat.txt`).
   * Run BatchMol to generate the NICS cluster inputs:
     ```bash
     python batch.py ts.irc.xyz bq_zmat.txt
     ```
     *Output:* `bq_zmat_output.xyz` (retaining exact Z-matrix probe positions across every frame) 
     and `bq_zmat_output_split.py`.
   * Configure the NMR method in `bq_zmat_output_split.py`, generate `run_bq_zmat_output_batch.sh`, 
   and run the NWChem calculations (`bq_zmat_output_*.out`).

2. **Tensor Extraction & Blender Export:**
   * Create the evaluation parameter file (`bq_zmat_out.txt`, setting `--type nics-out`, 
   `--nics_type dumbbell`, `-M bld-one`) and run BatchMol:
     ```bash
     python batch.py bq_zmat_output_*.out bq_zmat_out.txt
     ```
     *Output:* `dumbbell.glb`, `dumbbell_scalebar.glb`, `dumbbell_setup.py`, and `dumbbell.bdf`.

3. **Blender Setup & Rendering [3]:**
   * Import `dumbbell.glb` and `dumbbell_scalebar.glb` into `movie_template.blend`, 
   run `dumbbell_setup.py`, and render headlessly:
     ```bash
     blender -b dumbbell.blend -o //dumbbell -a > log_dumbbell.txt &
     ```
     *Output:* `dumbbell.mp4`.

---

#### 2b. NICS Mapping on Electron Density Isosurface (`--nics_grid iso` | `--nics_type iso`)

1. **Isosurface Probe Generation:**
   *(Requires the `.molden` sequence from step 1 to construct the density isosurface.)*
   * Run BatchMol using `iso_inp.txt` (`--type nics-inp --nics_grid iso -l 0.004 --nics_pts 100`):
     ```bash
     python batch.py ts.irc_*.molden iso_inp.txt
     ```
     *Output:* `iso_input.xyz` (with 100 `Bq` probes distributed on the density isosurface of each frame) 
     and `iso_input_split.py`.
   * Configure the NMR method in `iso_input_split.py`, generate `run_iso_input_batch.sh`, 
   and run the NWChem calculations (`iso_input_*.out`).

2. **Surface Interpolation & Blender Export:**
   * Run BatchMol with `iso_out.txt` (`--type nics-out --nics_grid iso --nics_type iso -M bld-one`):
     ```bash
     python batch.py iso_input_*.out iso_out.txt
     ```
     *Output:* `iso_output.glb`, `iso_output_scalebar.glb`, `iso_output_setup.py`, 
     and `iso_output.bdf`.

3. **Blender Setup & Rendering [3]:**
   * Import `iso_output.glb` and `iso_output_scalebar.glb` into `movie_template.blend`, 
   run `iso_output_setup.py`, and render headlessly:
     ```bash
     blender -b iso_output.blend -o //iso_output -a > log_iso_output.txt &
     ```
     *Output:* `iso_output.mp4`.

*Included example files:* `ts.nw`, `ts.irc.bxyz`, `ts.irc.fxyz`, `ts.irc.xyz`, `ts_split.py`, 
`bq_zmat.txt`, `bq_zmat_output.xyz`, `bq_zmat_output_split.py`, `bq_zmat_out.txt`, 
`dumbbell.glb`, `dumbbell_scalebar.glb`, `dumbbell_setup.py`, `dumbbell.bdf`, `dumbbell.blend`, 
`dumbbell.mp4`, `iso_inp.txt`, `iso_input.xyz`, `iso_input_split.py`, `iso_out.txt`, 
`iso_output.glb`, `iso_output_scalebar.glb`, `iso_output_setup.py`, `iso_output.bdf`, 
`iso_output.blend`, `iso_output.mp4`.

# Rendering Software:
[3] Blender Foundation (2026). Blender (Version 5.1): Cycles Rendering Engine [Computer software]. Retrieved from blender.org
[4] POV-Ray Team (2013). Persistence of Vision Raytracer (Version 3.7) [Computer software]. GNU Affero General Public License. Retrieved from povray.org
[5] Tomar, S. (2006). Converting video formats with FFmpeg. Linux Journal, 2006(146), 10.

## Installation

1. Clone the repository
    git clone https://github.com/ts-quantum/BatchMol
    cd BatchMol

2. Install dependencies (using a VENV is recommended)
    pip install -r requirements.txt

    Requirements
        Python 3.x
        PyVista
        PyScf
        ....

Note: Precompiled executables for macOS, Linux arm64, and Linux x64 are available under 'releases'.

## Usage

    python3 batch.py

## License
This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.