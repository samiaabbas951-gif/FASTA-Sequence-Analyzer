import streamlit as st
from collections import Counter
import csv
import io
import matplotlib.pyplot as plt

# ==============================
# DNA CODON TABLE AND CONSTANTS
# ==============================
CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G"
}
VALID_BASES = set("ATGCN")
STOP_CODONS = {"TAA", "TAG", "TGA"}

# ==============================
# CORE ANALYSIS FUNCTIONS
# ==============================
def read_fasta_text(text):
    records, header, sequence_parts = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(sequence_parts).upper()))
            header = line[1:].strip()
            sequence_parts = []
            if not header:
                raise ValueError("A FASTA header is empty.")
        else:
            if header is None:
                raise ValueError("FASTA header is missing. Every sequence must start with >.")
            sequence_parts.append("".join(line.split()).upper())
    if header is not None:
        records.append((header, "".join(sequence_parts).upper()))
    if not records:
        raise ValueError("No FASTA sequences found.")
    return records

def split_header(header):
    parts = header.split(maxsplit=1)
    return (parts[0] if parts else "", parts[1] if len(parts) > 1 else "")

def validate(sequence):
    return bool(sequence) and set(sequence).issubset(VALID_BASES)

def invalid_symbols(sequence):
    return sorted(set(sequence) - VALID_BASES)

def nucleotide_count(sequence):
    counts = Counter(sequence)
    return {base: counts[base] for base in "ATGCN"}

def gc_content(sequence):
    if not sequence:
        return 0
    counts = nucleotide_count(sequence)
    return ((counts["G"] + counts["C"]) / len(sequence)) * 100

def at_content(sequence):
    if not sequence:
        return 0
    counts = nucleotide_count(sequence)
    return ((counts["A"] + counts["T"]) / len(sequence)) * 100

def complement(sequence):
    return sequence.translate(str.maketrans("ATGCN", "TACGN"))

def reverse_complement(sequence):
    return complement(sequence)[::-1]

def transcribe(sequence):
    return sequence.replace("T", "U")

def translate(sequence):
    protein = ""
    for i in range(0, len(sequence) - 2, 3):
        codon = sequence[i:i + 3]
        if "N" in codon or not set(codon).issubset(VALID_BASES):
            amino_acid = "X"
        else:
            amino_acid = CODON_TABLE.get(codon, "X")
        if amino_acid == "*":
            break
        protein += amino_acid
    return protein

def find_codons(sequence):
    starts, stops = [], []
    for i in range(len(sequence) - 2):
        codon = sequence[i:i + 3]
        if codon == "ATG":
            starts.append(i + 1)
        if codon in STOP_CODONS:
            stops.append((codon, i + 1))
    return starts, stops

def motif_search(sequence, motif):
    positions, start = [], 0
    while True:
        position = sequence.find(motif, start)
        if position == -1:
            break
        positions.append(position + 1)
        start = position + 1
    return positions

def make_graphs(records):
    names, gc_values, at_values, lengths = [], [], [], []
    totals = Counter()
    for header, sequence in records:
        identifier, _ = split_header(header)
        names.append(identifier[:15])
        gc_values.append(gc_content(sequence))
        at_values.append(at_content(sequence))
        lengths.append(len(sequence))
        totals.update(nucleotide_count(sequence))
    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    axes[0, 0].bar(list("ATGCN"), [totals[x] for x in "ATGCN"])
    axes[0, 0].set_title("Nucleotide Composition")
    axes[0, 0].set_ylabel("Count")
    axes[0, 0].set_xlabel("Nucleotide")
    axes[0, 1].bar(names, gc_values)
    axes[0, 1].set_title("GC Content Comparison")
    axes[0, 1].set_ylabel("GC Content (%)")
    axes[0, 1].set_xlabel("Sequences")
    axes[1, 0].bar(names, at_values)
    axes[1, 0].set_title("AT Content Comparison")
    axes[1, 0].set_ylabel("AT Content (%)")
    axes[1, 0].set_xlabel("Sequences")
    axes[1, 1].bar(names, lengths)
    axes[1, 1].set_title("Sequence Length Distribution")
    axes[1, 1].set_ylabel("Length (bp)")
    axes[1, 1].set_xlabel("Sequences")
    for ax in (axes[0, 1], axes[1, 0], axes[1, 1]):
        ax.tick_params(axis="x", rotation=30)
    fig.tight_layout()
    return fig

def build_txt_report(records, filename, motif_results):
    lines = ["FASTA SEQUENCE ANALYZER REPORT", "=" * 55, "",
             f"File: {filename}", f"Number of sequences: {len(records)}", ""]
    for index, (header, sequence) in enumerate(records):
        identifier, description = split_header(header)
        counts = nucleotide_count(sequence)
        starts, stops = find_codons(sequence)
        lines += ["=" * 55, f"SEQUENCE {index + 1}", "=" * 55,
                  f"Identifier: {identifier}",
                  f"Description: {description or 'Not provided'}",
                  f"Full Header: {header}", f"Sequence: {sequence}",
                  f"Valid: {validate(sequence)}",
                  f"Invalid symbols: {invalid_symbols(sequence)}",
                  f"Length: {len(sequence)} bp", "", "NUCLEOTIDE COMPOSITION"]
        lines += [f"{base}: {counts[base]}" for base in "ATGCN"]
        lines += [f"GC Content: {gc_content(sequence):.2f}%",
                  f"AT Content: {at_content(sequence):.2f}%",
                  "", "RNA Sequence:", transcribe(sequence),
                  "", "Protein Sequence (Frame +1):", translate(sequence),
                  "", "Complement:", complement(sequence),
                  "", "Reverse Complement:", reverse_complement(sequence),
                  "", "Start Codon Positions:", str(starts),
                  "", "Stop Codons:", str(stops), "", "MOTIF SEARCH RESULTS"]
        if index in motif_results and motif_results[index]:
            for motif, positions in motif_results[index].items():
                lines += [f"Motif: {motif}", f"Number of matches: {len(positions)}",
                          f"Positions: {positions}"]
        else:
            lines.append("No motif search performed.")
        lines.append("")
    return "\n".join(lines)

def build_csv_report(records, motif_results):
    output = io.StringIO()
    writer = csv.writer(output)
    writer.writerow(["Identifier", "Description", "Full Header", "Sequence",
        "Valid", "Invalid Symbols", "Length", "A", "T", "G", "C", "N",
        "GC%", "AT%", "RNA", "Protein", "Complement", "Reverse Complement",
        "Start Codon Positions", "Stop Codons", "Motif Search Results"])
    for index, (header, sequence) in enumerate(records):
        identifier, description = split_header(header)
        counts = nucleotide_count(sequence)
        starts, stops = find_codons(sequence)
        motif_text = "; ".join(
            f"{motif}: {positions}" for motif, positions in motif_results.get(index, {}).items()
        ) or "No motif search performed"
        writer.writerow([identifier, description, header, sequence, validate(sequence),
            str(invalid_symbols(sequence)), len(sequence), counts["A"], counts["T"],
            counts["G"], counts["C"], counts["N"], round(gc_content(sequence), 2),
            round(at_content(sequence), 2), transcribe(sequence), translate(sequence),
            complement(sequence), reverse_complement(sequence), str(starts),
            str(stops), motif_text])
    return output.getvalue()

# ==============================
# STREAMLIT USER INTERFACE
# ==============================
st.set_page_config(page_title="FASTA Sequence Analyzer", page_icon="🧬", layout="wide")
st.title("🧬 FASTA SEQUENCE ANALYZER")
st.caption("Python-based bioinformatics tool for FASTA sequence analysis")

uploaded_file = st.file_uploader("Upload FASTA file", type=["fasta", "fa", "fna", "txt"])
if uploaded_file is not None:
    try:
        file_text = uploaded_file.getvalue().decode("utf-8")
        loaded_records = read_fasta_text(file_text)
        # Reinitialize motif results only when a different file is uploaded.
        file_signature = uploaded_file.name + str(len(uploaded_file.getvalue())) + str(hash(file_text))
        if st.session_state.get("file_signature") != file_signature:
            st.session_state["records"] = loaded_records
            st.session_state["filename"] = uploaded_file.name
            st.session_state["motif_results"] = {}
            st.session_state["file_signature"] = file_signature
    except Exception as error:
        st.error(f"FASTA Error: {error}")

records = st.session_state.get("records", [])
filename = st.session_state.get("filename", "")
motif_results = st.session_state.setdefault("motif_results", {})

if not records:
    st.info("Upload a FASTA file to begin sequence analysis.")
    st.markdown("**Accepted nucleotide symbols:** A, T, G, C and N")
    st.stop()

valid_count = sum(validate(seq) for _, seq in records)
col1, col2, col3, col4 = st.columns(4)
col1.metric("Sequences", len(records))
col2.metric("Valid sequences", valid_count)
col3.metric("Invalid sequences", len(records) - valid_count)
col4.metric("FASTA file", filename)

tab_analysis, tab_tools, tab_compare, tab_graphs, tab_reports = st.tabs(
    ["Sequence Analysis", "DNA Tools", "Comparison", "Visualizations", "Reports & Export"]
)

display_names = []
for header, sequence in records:
    identifier, description = split_header(header)
    label = identifier + ((" - " + description) if description else "")
    label += " [Valid]" if validate(sequence) else " [Invalid]"
    display_names.append(label)

with tab_analysis:
    st.subheader("Uploaded Sequences")
    selected_index = st.selectbox(
        "Select a sequence to inspect",
        range(len(records)),
        format_func=lambda i: display_names[i],
        key="analysis_sequence"
    )
    header, sequence = records[selected_index]
    identifier, description = split_header(header)
    counts = nucleotide_count(sequence)
    starts, stops = find_codons(sequence)
    st.markdown(f"**Identifier:** {identifier}  \n**Description:** {description or 'Not provided'}")
    a, b, c, d = st.columns(4)
    a.metric("Length", f"{len(sequence)} bp")
    b.metric("Validation", "Valid" if validate(sequence) else "Invalid")
    c.metric("GC Content", f"{gc_content(sequence):.2f}%")
    d.metric("AT Content", f"{at_content(sequence):.2f}%")
    if not validate(sequence):
        st.warning(f"Invalid symbols found: {invalid_symbols(sequence)}")
    st.markdown("#### Nucleotide Composition")
    st.dataframe([{"Nucleotide": base, "Count": counts[base]} for base in "ATGCN"],
                 hide_index=True, use_container_width=True)
    st.markdown("#### Codon Analysis")
    st.write("Start codon (ATG) positions:", starts)
    st.write("Stop codons (codon, position):", stops)
    with st.expander("Show DNA, RNA and protein sequences"):
        st.text_area("DNA sequence", sequence, height=90)
        st.text_area("RNA sequence", transcribe(sequence), height=90)
        st.text_area("Protein sequence (Reading Frame +1)", translate(sequence), height=90)
    with st.expander("Show complement sequences"):
        st.text_area("Complement", complement(sequence), height=90)
        st.text_area("Reverse complement", reverse_complement(sequence), height=90)
    with st.expander("Motif search results for this sequence"):
        results = motif_results.get(selected_index, {})
        if results:
            for motif, positions in results.items():
                st.write(f"**{motif}** | Matches: {len(positions)} | Positions: {positions}")
        else:
            st.write("No motif search performed yet.")

with tab_tools:
    st.subheader("DNA Tools")
    tool_index = st.selectbox("Select sequence", range(len(records)),
        format_func=lambda i: display_names[i], key="tools_sequence")
    tool_header, tool_sequence = records[tool_index]
    tool_name = st.selectbox("Choose an operation", [
        "Complement", "Reverse Complement", "Transcription (DNA to RNA)",
        "Translation (Frame +1)", "Start/Stop Codon Analysis"
    ])
    if tool_name == "Complement":
        st.text_area("Complement sequence", complement(tool_sequence), height=120)
    elif tool_name == "Reverse Complement":
        st.text_area("Reverse complement sequence", reverse_complement(tool_sequence), height=120)
    elif tool_name == "Transcription (DNA to RNA)":
        st.text_area("RNA sequence", transcribe(tool_sequence), height=120)
    elif tool_name == "Translation (Frame +1)":
        st.text_area("Protein sequence", translate(tool_sequence), height=120)
    else:
        starts, stops = find_codons(tool_sequence)
        st.write("Start codon (ATG) positions:", starts)
        st.write("Stop codons (codon, position):", stops)

    st.markdown("#### User-defined Motif Search")
    motif_input = st.text_input("Enter DNA motif (A, T, G, C or N)", key="motif_input")
    if st.button("Search Motif", key="search_motif"):
        motif = motif_input.strip().upper()
        if not motif:
            st.warning("Please enter a motif.")
        elif not set(motif).issubset(VALID_BASES):
            st.error("Use only A, T, G, C or N.")
        else:
            positions = motif_search(tool_sequence, motif)
            motif_results.setdefault(tool_index, {})[motif] = positions
            st.success(f"Motif: {motif} | Number of matches: {len(positions)}")
            st.write("Positions (1-based):", positions)
            if not positions:
                st.info("No matches found.")

with tab_compare:
    st.subheader("Sequence Comparison")
    st.caption("Method: simple same-position comparison. This is not a sequence alignment method.")
    if len(records) < 2:
        st.warning("Upload at least two sequences to compare.")
    else:
        comparison_rows = []
        for i in range(len(records)):
            for j in range(i + 1, len(records)):
                name1, seq1 = records[i]
                name2, seq2 = records[j]
                common = min(len(seq1), len(seq2))
                matches = sum(seq1[k] == seq2[k] for k in range(common))
                identity = (matches / common * 100) if common else 0
                comparison_rows.append({
                    "Sequence 1": split_header(name1)[0],
                    "Sequence 2": split_header(name2)[0],
                    "Compared positions": common,
                    "Matching bases": matches,
                    "Simple identity (%)": round(identity, 2)
                })
        st.dataframe(comparison_rows, hide_index=True, use_container_width=True)

with tab_graphs:
    st.subheader("Four Required Visualizations")
    graph_fig = make_graphs(records)
    st.pyplot(graph_fig, use_container_width=True)
    graph_buffer = io.BytesIO()
    graph_fig.savefig(graph_buffer, format="png", dpi=300, bbox_inches="tight")
    plt.close(graph_fig)
    st.download_button("Download Graphs (PNG)", graph_buffer.getvalue(),
        file_name="FASTA_Analysis_Graphs.png", mime="image/png")

with tab_reports:
    st.subheader("Export Reports")
    st.write("The report includes sequence IDs, descriptions, lengths, validation, nucleotide composition, GC/AT content, codons, motif results, transcription, translation and complementary sequences.")
    txt_report = build_txt_report(records, filename, motif_results)
    csv_report = build_csv_report(records, motif_results)
    left, right = st.columns(2)
    left.download_button("Download TXT Report", txt_report,
        file_name="FASTA_Analysis_Report.txt", mime="text/plain")
    right.download_button("Download CSV Report", csv_report,
        file_name="FASTA_Analysis_Report.csv", mime="text/csv")
    st.markdown("#### Report Preview")
    st.text_area("TXT report preview", txt_report, height=300)
