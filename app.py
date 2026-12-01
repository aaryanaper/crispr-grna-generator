import gradio as gr
from grna_generator import find_grnas

# Main function to run the gRNA finder
def run(sequence, mutation_pos, mutant_nt):
    try:
        mutation_pos = int(mutation_pos)
        result = find_grnas(sequence, mutation_pos, mutant_nt)

        # The output is formatted to display the results in a user-friendly manner
        out = []
        out.append(f"Sequence length: {result['sequence_length']}")
        out.append(f"Wild-type base at mutation site: {result['wildtype_base']}")
        out.append("")
        out.append("Mutant sequence:")
        out.append(result["mutant_sequence"])
        out.append("")
        out.append("Candidate guide RNAs:")

        if not result["candidates"]:
            # It is possible that no candidate gRNAs are found for the given mutation locus and DNA sequence.
            # This is a valid outcome and should be handled gracefully in the output.
            out.append("No candidate guides found.")
        else:
            # The candidates are sorted by the position of the mutaion within the gRNA. 
            # Proximity to the PAM is important for the efficiency of the CRISPR-Cas9 system.
            # enumerate is used to number the candidates in the output for clarity.
            for i, c in enumerate(result["candidates"], 1):
                out.append(f"Candidate {i}")
                out.append(f"Guide: {c['guide']}")
                out.append(f"PAM: {c['pam']}")
                out.append(f"Full target: {c['full_target']}")
                out.append(f"Mutation position in guide: {c['mutation_pos_in_guide']}")
                out.append(f"Classification: {c['classification']}")
                out.append(f"PAM location: {c['pam_location']}")
                out.append("")

        return "\n".join(out)

    # Better exception handling should be added as an enhancement
    # The current implementation catches all exceptions and returns a generic error message.
    except Exception as e:
        return f"Error: {str(e)}"

# The UI interface for the gRNA finder using Gradio
# Simple to use web interface for inputting the DNA sequence, mutation position, and mutant nucleotide
# The output will display the results of the gRNA search, including candidate guides and their classifciation as proximal or distal
# Gradio allows the application to be run in a web browser
# This makes the program accessible to users from anywhere without the need to install any software or any dependencies
iface = gr.Interface(
    fn=run,
    inputs=[
        gr.Textbox(label="DNA String (100–120 letters)", lines=4),
        gr.Textbox(label="Mutation Position (1-based)"),
        gr.Textbox(label="Mutant Nucleotide")
    ],
    outputs="text",
    title="CRISPR gRNA Finder"
)

iface.launch()