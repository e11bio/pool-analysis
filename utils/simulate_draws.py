import random
from collections import Counter
import math
import argparse


def simulate_sampling(total_sequences, sample_size, num_simulations, threshold):
    sequences_above_threshold = 0
    total_above_threshold = 0

    for _ in range(num_simulations):
        sample = [random.randint(1, total_sequences) for _ in range(sample_size)]
        counts = Counter(sample)
        above_threshold = sum(1 for count in counts.values() if count > threshold)
        if above_threshold > 0:
            sequences_above_threshold += 1
            total_above_threshold += above_threshold

    prob_above_threshold = sequences_above_threshold / num_simulations
    avg_sequences_above_threshold = total_above_threshold / num_simulations
    return prob_above_threshold, avg_sequences_above_threshold



def main():
    
    parser = argparse.ArgumentParser(description="Simulate sequence sampling and calculate probabilities.")
    parser.add_argument("-n", "--num_sequences", type=int, default=27791, help="Total number of sequences")
    parser.add_argument("-s", "--sample_size", type=int, default=5000, help="Sample size")
    parser.add_argument("-t", "--threshold", type=int, default=None, help="Threshold for counting sequences")
    parser.add_argument("-i", "--num_simulations", type=int, default=500, help="Number of simulations to run")
    args = parser.parse_args()

    # Determine threshold if not provided
    if args.threshold is None:
        if args.sample_size < args.num_sequences:
            args.threshold = 1
        else:
            args.threshold = args.sample_size // args.num_sequences

    # Run simulation
    prob, avg_count = simulate_sampling(args.num_sequences, args.sample_size, args.num_simulations, args.threshold)

    print(f"Total sequences: {args.num_sequences}")
    print(f"Sample size: {args.sample_size}")
    print(f"Threshold: {args.threshold}")
    print(f"Number of simulations: {args.num_simulations}")
    print(f"Probability of at least one sequence appearing more than {args.threshold} times: {prob:.4f}")
    print(f"Expected number of sequences appearing more than {args.threshold} times: {avg_count:.2f}")

    # Theoretical calculation
    # p = 1 / args.num_sequences
    # expected_count = args.sample_size * sum(k * math.comb(args.sample_size, k) * (p**k) * ((1-p)**(args.sample_size-k)) for k in range(args.threshold+1, args.sample_size+1))
    # print(f"Theoretical expected number: {expected_count:.2f}")

if __name__ == "__main__":
    main()