"""
DNA Sequence Alignment Analysis Tool
Compares two ITS (Internal Transcribed Spacer) sequences using Biopython

ITS sequences are regions of ribosomal DNA that are commonly used for:
- Species identification in fungi and plants
- Phylogenetic analysis
- Biodiversity studies
"""

import Bio
from Bio import Align
from Bio.Seq import Seq


def setup_aligner():
    """
    Configure the pairwise sequence aligner with scoring parameters
    
    Returns:
        Align.PairwiseAligner: Configured aligner object
    """
    # Create a pairwise aligner object for comparing two sequences
    aligner = Align.PairwiseAligner()

    # Scoring scheme: defines how alignment quality is calculated
    aligner.match_score = 1.0  # Award +1 point for each matching nucleotide (A-A, T-T, G-G, C-C)
    aligner.mismatch_score = -1.0  # Subtract 1 point for each mismatch (A-T, G-C, etc.)
    aligner.gap_score = -1.0  # Subtract 1 point for each gap (insertion or deletion)

    # Local alignment mode: finds the best matching subsequence within the sequences
    # Alternative is 'global' which aligns the entire sequences end-to-end
    aligner.mode = "local"

    return aligner


def analyze_sequences(seq1, seq2, seq1_name="ITS1", seq2_name="ITS2"):
    """
    Perform comprehensive sequence alignment analysis
    
    Args:
        seq1 (str): First DNA sequence to compare
        seq2 (str): Second DNA sequence to compare
        seq1_name (str): Name/label for first sequence
        seq2_name (str): Name/label for second sequence
        
    Returns:
        Bio.Align.Alignment: Best alignment object containing detailed results
    """

    # Display Biopython version for reproducibility
    print(f"Biopython version: {Bio.__version__}")
    print("=" * 60)

    # Basic sequence information display
    print(f"Sequence Analysis:")
    print(f"{seq1_name} length: {len(seq1)} nucleotides"
          )  # Show sequence lengths in base pairs
    print(f"{seq2_name} length: {len(seq2)} nucleotides")
    print("=" * 60)

    # Initialize the aligner with our scoring parameters
    aligner = setup_aligner()

    # Calculate the numerical alignment score (higher = better alignment)
    alignment_score = aligner.score(seq1, seq2)
    print(f"Alignment Score: {alignment_score}")

    # Perform the actual alignment - this returns all possible alignments
    alignments = aligner.align(seq1, seq2)
    # Get the best (highest scoring) alignment
    best_alignment = alignments[0]

    # Display the visual representation of the alignment
    print("\nBest Local Alignment:")
    print("-" * 60)
    print(best_alignment)  # Shows aligned sequences with match indicators

    # Extract detailed statistics from the alignment
    print("\nAlignment Statistics:")
    print(f"Score: {best_alignment.score}")

    # Calculate the length of the aligned region
    # aligned[0][0] contains coordinates for the first sequence (target)
    # aligned[1][0] contains coordinates for the second sequence (query)
    aligned_length = best_alignment.aligned[0][0][1] - best_alignment.aligned[
        0][0][0]
    print(f"Aligned region length: {aligned_length} bp")

    # Estimate similarity percentage based on alignment score
    # This is an approximation: positive scores indicate matches, negative indicate mismatches/gaps
    matches = best_alignment.score + (aligned_length -
                                      best_alignment.score) / 2
    similarity_percent = (matches /
                          aligned_length) * 100 if aligned_length > 0 else 0
    print(f"Similarity: {similarity_percent:.1f}%")

    # Extract and display the coordinates of aligned regions in both sequences
    target_start, target_end = best_alignment.aligned[0][
        0]  # Start and end positions in sequence 1
    query_start, query_end = best_alignment.aligned[1][
        0]  # Start and end positions in sequence 2

    print(f"\nAligned Regions:")
    print(f"{seq1_name} region: positions {target_start}-{target_end}")
    print(f"{seq2_name} region: positions {query_start}-{query_end}")

    return best_alignment


def main():
    """
    Main function to execute sequence alignment analysis
    Defines the ITS sequences and performs comprehensive comparison
    """

    # Define ITS sequences for comparison
    # ITS1: Internal Transcribed Spacer 1 sequence (142 nucleotides)
    ITS1 = "ACGAGTTTACACTCCCAAACCCACTGTGAACCTGTACCTTTAGTTGCCTCGGCGTGCGTCTAGGCGCCCGCCGGGGGACCCAAACTCTTCTGTATCTTCCCCCTAGGGGCATGTCTGAGTGGATTTTAAATCAAATGAATCA"

    # ITS2: Internal Transcribed Spacer 2 sequence (151 nucleotides)
    ITS2 = "CTCCCTCAAACCGCTGGGTTTGGTGTTGAGCAATACGACTTGGGTTTGCTTGAAAGACGGTAGTGGTAAGGCGGGATCGCTTTGACAATGGCTTAGGTCTAACCAAAAACATTGCTTGCGGCGGTAACGTCCACCACGTATATCTTCAAAC"

    # Perform the main alignment analysis
    alignment = analyze_sequences(ITS1, ITS2)

    # Additional sequence composition analysis
    print("\n" + "=" * 60)
    print("Sequence Composition Analysis:")

    # Analyze nucleotide composition for both sequences
    for name, seq in [("ITS1", ITS1), ("ITS2", ITS2)]:
        # Create a Seq object for potential future operations (reverse complement, translation, etc.)
        seq_obj = Seq(seq)

        # Calculate GC content - important for DNA stability and melting temperature
        # Higher GC content = more stable DNA due to 3 hydrogen bonds vs 2 in AT pairs
        gc_content = (seq.count('G') + seq.count('C')) / len(seq) * 100

        print(f"\n{name}:")
        print(f"  GC content: {gc_content:.1f}%")

        # Count individual nucleotides - useful for detecting composition bias
        print(
            f"  A: {seq.count('A')}, T: {seq.count('T')}, G: {seq.count('G')}, C: {seq.count('C')}"
        )


# Standard Python idiom: only run main() if this script is executed directly
# (not when imported as a module)
if __name__ == "__main__":
    main()
