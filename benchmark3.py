import subprocess
import os
from multiprocessing import Pool
from threading import Lock

# Define the command template
cmd_template = "./target/release/fluido --target-concentration {concentration} --input-space 1.0 --input-space 0.0 --time-limit 180 --show-dot"

# Range of target concentrations (from 1/256 to 255/256)
concentrations = [i / 256.0 for i in range(1, 256)]

# Global variables for progress tracking
total_experiments = 0
completed_experiments = 0
progress_lock = Lock()
report_frequency = 5  # Report progress every 5 completed experiments

def is_result_valid(filename):
    """Check if the result file contains a valid result."""
    if not os.path.exists(filename):
        return False
    with open(filename, 'r') as f:
        for line in f:
            if line.startswith("best expr:"):
                return True
    return False

def report_progress():
    """Report the current progress."""
    global completed_experiments, total_experiments
    remaining = total_experiments - completed_experiments
    print(f"Progress: {completed_experiments}/{total_experiments} completed. Remaining: {remaining}")

# Function to run the command and save output to a file
def run_experiment(concentration):
    global completed_experiments
    # Format the command with the current concentration
    cmd = cmd_template.format(concentration=concentration)
    
    # Create the filename based on the concentration
    numerator = int(concentration * 256)
    filename = f"result/{numerator}_256.result"
    
    # Check if the file already exists and contains a valid result
    if is_result_valid(filename):
        print(f"Skipping existing valid result: {filename}")
        with progress_lock:
            completed_experiments += 1
            if completed_experiments % report_frequency == 0:
                report_progress()
        return concentration, 0
    
    # Ensure the directory exists
    os.makedirs(os.path.dirname(filename), exist_ok=True)
    
    # Run the command and capture output
    with open(filename, "w") as f:
        result = subprocess.run(cmd, shell=True, stdout=f, stderr=subprocess.STDOUT)
    
    print(f"Completed experiment: {filename}")
    with progress_lock:
        completed_experiments += 1
        if completed_experiments % report_frequency == 0:
            report_progress()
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

# Function to get the list of concentrations that haven't been processed yet or have invalid results
def get_remaining_concentrations():
    completed = set()
    for filename in os.listdir("result"):
        if filename.endswith(".result"):
            filepath = os.path.join("result", filename)
            if is_result_valid(filepath):
                numerator = int(filename.split("_")[0])
                completed.add(numerator / 256.0)
    
    return [c for c in concentrations if c not in completed]

# Main function to manage parallel execution
def main(parallelism=4):
    global total_experiments
    # Get the list of remaining concentrations
    remaining_concentrations = get_remaining_concentrations()
    total_experiments = len(remaining_concentrations)
    print(f"Remaining experiments: {total_experiments}")
    
    # Chunk the remaining concentrations list into groups based on parallelism
    concentration_chunks = chunk_list(remaining_concentrations, parallelism)
    
    # Create a pool of workers
    with Pool(parallelism) as pool:
        # Run the experiments in parallel, distributing chunks of concentrations to each worker
        for chunk in concentration_chunks:
            pool.map(run_experiment, chunk)
    
    print("All experiments completed.")

if __name__ == "__main__":
    # You can modify the parallelism level by changing this value
    main(parallelism=8)
