# The code to traverse through the DNA sequence and look for potential PAM and guide RNAs
def find_grnas(sequence, mutation_pos, mutant_nt, window=40):
    # Converts the DNA sequence to upper case and removes whitespaces trailing and leading
    # Could be enhanced to remove all whitespaces even in between the sequence
    sequence = sequence.upper().strip()
    mutant_nt = mutant_nt.upper().strip()

    # Validate the inputs
    # This should be enhanced to accept longer sequences. 
    # However, for the guide RNA to be efficient, the mismatch with the WT allele should lie close to the PAM and mutation locus.
    if not (100 <= len(sequence) <= 120):
        raise ValueError(f"Sequence length must be between 100 and 120. Got {len(sequence)}")

    # Validate that the sequence only contains the DNA nucleotides
    if any(ch not in "ATCG" for ch in sequence):
        raise ValueError("Sequence must contain only A, T, C, and G")

    # Validate that the mutatnt nucleotide is one of the four DNA nucleotides
    if mutant_nt not in {"A", "T", "C", "G"}:
        raise ValueError("Mutant nucleotide must be one of A, T, C, or G")

    # Validate that the mutation locus/position is within the input DNA sequence length.
    if not (1 <= mutation_pos <= len(sequence)):
        raise ValueError("Mutation position is out of range")

    # Validate that the mutant nucleotide is different from the WT nucleotide at the mutation position
    mutation_idx = mutation_pos - 1
    wildtype_base = sequence[mutation_idx]

    # Validate that the mutant nucleotide is differernt from the WT nucleotide at the given mutation locus.
    if wildtype_base == mutant_nt:
        raise ValueError("Mutant nucleotide must be different from the wild-type base")

    # Build mutant string by replacing the base at the mutation position
    mutant_sequence = sequence[:mutation_idx] + mutant_nt + sequence[mutation_idx + 1:]

    # The search window is set to 40 nt both sides of the mutation locus.
    # The max function is used to ensure that the start index is not negative
    # The min function is used to ensure that the end index does not exceed the length of the DNA sequence.
    start = max(0, mutation_idx - window)
    end = min(len(mutant_sequence) - 2, mutation_idx + window + 1)

    candidates = []

    # Search for PAMs near the mutation
    # PAM sequence is 3 nucleotides long, so we need to ensure that we don't go out of bounds when slicing
    for i in range(start, end):
        pam = mutant_sequence[i:i+3]

        # Find NGG PAMs only in the given string
        # PAM - protospacer adjacent motif, for SpCas9, the PAM is NGG, where N can be any DNA nucleotide (A,C,G,T)
        if len(pam) == 3 and pam[1:] == "GG":
            guide_start = i - 20
            guide_end = i

            # Need a full 20-character guide to the left of the PAM
            # Cas9 cuts 3-4 nucleotides upstream of the PAM,
            # So the mutation should be within the 20-nt gudie sequence
            if guide_start < 0:
                continue

            # The guide RNA candidate is considered only if the mutation locus is within the 20-nt gRNA
            # Keep only if the mutation lies inside the guide
            if not (guide_start <= mutation_idx < guide_end):
                continue

            guide = mutant_sequence[guide_start:guide_end]
            full_target = guide + pam
            mutation_pos_in_guide = (mutation_idx - guide_start) + 1  # 1-based

            # PAM proximal - 10 nt from the PAM 
            # PAM distal - 10-20 nt from the PAM
            if mutation_pos_in_guide >= 11:
                classification = "high-stringency (PAM-proximal)"
            else:
                classification = "moderate-stringency (PAM-distal)"

            candidates.append({
                "guide": guide,
                "pam": pam,
                "full_target": full_target,
                "mutation_pos_in_guide": mutation_pos_in_guide,
                "classification": classification,
                "pam_location": f"{i+1}-{i+3}"
            })

    # Sort so guides with mutation closer to PAM come first
    candidates.sort(key=lambda x: -x["mutation_pos_in_guide"])

    return {
        "sequence_length": len(sequence),
        "wildtype_base": wildtype_base,
        "mutant_sequence": mutant_sequence,
        "candidates": candidates
    }