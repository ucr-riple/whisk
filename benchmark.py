import subprocess
import os
from multiprocessing import Pool

# Define the command template
cmd_template = "./target/release/fluido --target-concentration {concentration} --input-space 1.0 --input-space 0.0 --time-limit 180 --show-dot"

# Range of target concentrations (from 1/256 to 255/256)
concentrations = [i / 256.0 for i in range(1, 256)]

# Function to run the command and save output to a file
def run_experiment(concentration):
    # Format the command with the current concentration
    cmd = cmd_template.format(concentration=concentration)
    
    # Create the filename based on the concentration
    numerator = int(concentration * 256)
    filename = f"result/{numerator}_256.result"
    
    # Ensure the directory exists
    os.makedirs(os.path.dirname(filename), exist_ok=True)
    
    # Run the command and capture output
    with open(filename, "w") as f:
        result = subprocess.run(cmd, shell=True, stdout=f, stderr=subprocess.STDOUT)
    
    # Return the result for logging purposes (optional)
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

# Main function to manage parallel execution
def main(parallelism=4):
    # Chunk the concentrations list into groups based on parallelism
    concentration_chunks = chunk_list(concentrations, parallelism)
    
    # Create a pool of workers
    with Pool(parallelism) as pool:
        # Run the experiments in parallel, distributing chunks of concentrations to each worker
        for chunk in concentration_chunks:
            pool.map(run_experiment, chunk)
    
    print("All experiments completed.")

if __name__ == "__main__":
    # You can modify the parallelism level by changing this value
    main(parallelism=6)

