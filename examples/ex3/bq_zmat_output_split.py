# --- CONFIGURATION: ADJUST BEFORE RUNNING ---
##### created by BatchMol 4.5 (C) 2026 by Dr. Tobias Schulz
##### This Python Script will create a series of NWChem NICS Input files from 
##### a given IRC Trajectory along with a "run_bq_zmat_output_batch.sh" script
### Edit method, basis set, etc. here
charge = '0'	# e.g. '0'	
mult = 'mult 1' # e.g. 'mult 1' for dft or 'singlet' for scf		
basis = '6-31G' # e.g. '6-31G'
method_type = 'dft' # or 'scf' or 'dft'
dft_method = 'xc b3lyp' # e.g. 'xc b3lyp'
method_details = f"""
 {dft_method}
 {mult}   
"""
### directories will be created by the "run_bq_zmat_output_batch.sh" script
work_dir = 'calc'
scr_dir = 'scr'
### adapt to your specific environment
nw_cmd = 'mpiexec -np 8 nwchem'
# pre-configured by BatchMol
inp_file = 'bq_zmat_output.xyz'	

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
    
    wrapper_name = f"run_{base}_batch.sh"
    with open(wrapper_name, 'w') as w:
        w.write("#!/bin/bash\n\n")
        w.write(f"mkdir -p ./{work_dir}\n\n")
        w.write(f"mkdir -p ./{scr_dir}\n\n")
        for i in range(steps):
            xyz_list = lines[i*block_size + 2 : (i+1)*block_size]
            xyz_body = "".join(xyz_list).rstrip()
            
            # --- RUNTIME DYNAMIC BASIS SCANNER FOR BQ ATOMS ---
            found_elements = set()
            for line in xyz_list:
                tokens = line.strip().split()
                if tokens:
                    sym = tokens[0]
                    if sym != 'bqH':
                        found_elements.add(sym)
            
            element_basis_lines = []
            for element in sorted(found_elements):
                element_basis_lines.append(f"  {element} library {basis}")
            full_element_basis_text = "\n".join(element_basis_lines)

            basis_block = f"""basis
{full_element_basis_text}
  bqH s
            100000.0   0.0000001
end"""

            body = f"""Title {base}_{i:03d}
echo
start {base}_{i:03d} 

memory 10000 mb

permanent_dir ./{work_dir}
scratch_dir   ./{scr_dir}

charge {charge}
set geom:dont_verify .true.
geometry units angstroms noautoz
{xyz_body} 
end


{basis_block}

{method_type}
{method_details}
end

task {method_type} energy ignore

property
 shielding
 print low
end

task {method_type} property ignore 
"""
            inp = f"{base}_{i:03d}.nw"
            out = f"{base}_{i:03d}.out"
            with open(inp, 'w') as f_inp:
                f_inp.writelines(body)
            
            w.write(f"{nw_cmd} {inp} > {out} 2>&1 && \\\n" )
                        
            w.write(f"echo 'Frame {i:03d} finished.'\n\n")
    os.chmod(wrapper_name, 0o755)
    print(f"Done. Created {steps} inputs and shell script: {wrapper_name}")	

if __name__ == "__main__":
    missing = [name for name, val in [("Charge", charge), ("Basis", basis), ("Method", method_type)] if not str(val)]
    if missing:
        print(f"Error: Input missing: {', '.join(missing)}")
        sys.exit()
    run_split()
