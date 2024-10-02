import subprocess
import os
from multiprocessing import Pool

cmd_template = "./target/release/fluido --target-concentration {concentration} --input-space 1.0 --input-space 0.0 --time-limit 180 --show-dot"

concentrations = [i / 256.0 for i in range(1, 256)]

def run_experiment(concentration):
    cmd = cmd_template.format(concentration=concentration)
    
    numerator = int(concentration * 256)
    filename = f"result/{numerator}_256.result"
    
    if os.path.exists(filename):
        print(f"Skipping existing result: {filename}")
        return concentration, 0
    
    os.makedirs(os.path.dirname(filename), exist_ok=True)
    
    with open(filename, "w") as f:
        result = subprocess.run(cmd, shell=True, stdout=f, stderr=subprocess.STDOUT)
    
    print(f"Completed experiment: {filename}")
    return concentration, result.returncode

# Function to chunk the list of concentrations
def chunk_list(lst, n):
    """Splits the list into n approximately equal-sized chunks."""
    avg = len(lst) / float(n)
    out = []
    last = 0.0
    while last < len(lst):
        out.append(lst[int(last):int(last + avg)])
        last += avg
    return out

# Function to get the list of concentrations that haven't been processed yet
def get_remaining_concentrations():
    completed = set()
    for filename in os.listdir("result"):
        if filename.endswith(".result"):
            numerator = int(filename.split("_")[0])
            completed.add(numerator / 256.0)
    
    return [c for c in concentrations if c not in completed]

def main(parallelism=4):
    remaining_concentrations = get_remaining_concentrations()
    print(f"Remaining experiments: {len(remaining_concentrations)}")
    
    concentration_chunks = chunk_list(remaining_concentrations, parallelism)
    
    with Pool(parallelism) as pool:
        for chunk in concentration_chunks:
            pool.map(run_experiment, chunk)
    
    print("All experiments completed.")

if __name__ == "__main__":
    main(parallelism=8)
