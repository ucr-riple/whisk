import os
import re
from statistics import mean

def parse_best_expr(file_content):
    match = re.search(r'best expr: (.+)', file_content)
    if match:
        return match.group(1)
    return None

def substitute_and_evaluate(expr):
    def substitute(match):
        concentration = float(match.group(1))
        return '(fluid 1 1)' if concentration >= 0.5 else '(fluid 0 1)'
    
    substituted = re.sub(r'\(fluid ([-\d.]+) 1\)', substitute, expr)
    
    def evaluate(expr):
        expr = expr.strip()
        if expr.startswith('(fluid'):
            return float(expr.split()[1])
        elif expr.startswith('(mix'):
            inner = expr[4:-1].strip()
            paren_count = 0
            split_index = 0
            for i, char in enumerate(inner):
                if char == '(':
                    paren_count += 1
                elif char == ')':
                    paren_count -= 1
                elif char == ' ' and paren_count == 0:
                    split_index = i
                    break
            if split_index == 0:
                raise ValueError(f"Invalid mix expression: {expr}")
            left = inner[:split_index].strip()
            right = inner[split_index:].strip()
            return (evaluate(left) + evaluate(right)) / 2
        else:
            raise ValueError(f"Unknown expression type: {expr}")
    
    return substituted, evaluate(substituted)

def count_mix_operations(expr):
    return expr.count('mix')

def count_reactants(expr):
    return expr.count('(fluid 1 1)')

def collect_and_process_exprs(directory):
    results = {}
    mix_counts = []
    reactant_counts = []
    
    for filename in os.listdir(directory):
        if filename.endswith('.result'):
            file_path = os.path.join(directory, filename)
            parts = filename.rsplit('.', 1)[0].split('_')
            if len(parts) != 2:
                print(f"Skipping file with unexpected name format: {filename}")
                continue
            try:
                key, total = map(int, parts)
            except ValueError:
                print(f"Skipping file with non-integer values: {filename}")
                continue
            expected_ratio = key / total
            
            with open(file_path, 'r') as file:
                content = file.read()
                best_expr = parse_best_expr(content)
                
                if best_expr:
                    try:
                        substituted, evaluated = substitute_and_evaluate(best_expr)
                        mix_count = count_mix_operations(best_expr)
                        reactant_count = count_reactants(substituted)
                        mix_counts.append(mix_count)
                        reactant_counts.append(reactant_count)
                        
                        results[filename] = {
                            'expected_ratio': expected_ratio,
                            'actual_ratio': evaluated,
                            'mix_count': mix_count,
                            'reactant_count': reactant_count,
                            'is_correct': abs(expected_ratio - evaluated) < 1e-6
                        }
                    except ValueError as e:
                        print(f"Error processing {filename}:")
                        print(f"  Expression: {best_expr}")
                        print(f"  Error: {str(e)}")
                        print()
    
    return results, mix_counts, reactant_counts

# Usage
directory = 'result'  # Current directory, change this if files are in a different directory
results, mix_counts, reactant_counts = collect_and_process_exprs(directory)

# Print the results
for filename, data in results.items():
    print(f"{filename}:")
    print(f"  Expected ratio: {data['expected_ratio']}")
    print(f"  Actual ratio: {data['actual_ratio']}")
    print(f"  Mix operations: {data['mix_count']}")
    print(f"  Reactant count: {data['reactant_count']}")
    print(f"  Correct: {'Yes' if data['is_correct'] else 'No'}")
    print()

# Calculate and print the average mix operations and reactant count
if mix_counts and reactant_counts:
    average_mix_operations = mean(mix_counts)
    average_reactant_count = mean(reactant_counts)
    print(f"Average mix operations: {average_mix_operations:.3f}")
    print(f"Average reactant count: {average_reactant_count:.3f}")
else:
    print("No valid results to calculate averages.")

# Print summary of correct results
correct_count = sum(1 for data in results.values() if data['is_correct'])
total_count = len(results)
if total_count > 0:
    print(f"Correct results: {correct_count}/{total_count} ({correct_count/total_count*100:.2f}%)")
else:
    print("No valid results to calculate correctness.")
