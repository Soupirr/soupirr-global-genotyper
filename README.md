<div align="center">

<img width="200" alt="icon" src="https://github.com/user-attachments/assets/8078d8f8-d075-48ce-b521-b8d69b227091" />

</div>

# Soupirr's Global Genotyper

![Python](https://img.shields.io/badge/python-3.10+-3776AB?logo=python&logoColor=white)
![Streamlit](https://img.shields.io/badge/streamlit-1.57.0-FF4B4B?logo=streamlit&logoColor=white)
![Windows](https://img.shields.io/badge/Windows-0078D4?logo=windows&logoColor=white)
![Linux](https://img.shields.io/badge/Linux-FCC624?logo=linux&logoColor=black)
![GitHub release](https://img.shields.io/github/v/release/Soupirr/soupirr-global-genotyper)
![License](https://img.shields.io/badge/license-MIT-green)

A Streamlit web/local application for identifying pathogen genotypes and predicting pathogenicity from nucleotide sequences.

The tool is **pathogen-agnostic**: each "entry" is a self-contained reference dataset (a FASTA database plus optional pathogenicity/motif configuration) for a given pathogen and gene. Bundled entries include Newcastle Disease Virus (F gene), Avian Influenza (HA gene), and Bluetongue/Epizootic Hemorrhagic Disease Virus (VP2 gene), but adding a new pathogen only requires a correctly formatted reference FASTA and no code changes.

For more information on how to use the app and how to add new entries, see the [**WIKI**](https://github.com/Soupirr/soupirr-global-genotyper/wiki/).

---

## Download

| Platform | How to run it |
|---|---|
| **Windows** | Pre-built archive on the [Releases page](../../releases/latest): download the `.zip` of the latest tag, unzip it, double-click `Soupirr's Genotyper.exe`. Install it in a folder you can write to (not `C:\Program Files`), so the app can add reference datasets and save your theme. |
| **Linux** | From source, see below. No binary is published. |
| **macOS** | Untested. The source should run, the packaged build is Windows-only. |

---

## Run from source (Linux / WSL)

### Requirements

**Python 3.10 or later** (the code uses `X | None` annotations evaluated at
runtime, which fail on 3.9). Install the external tools — they are only needed
for the phylogenetic trees, the rest of the application works without them:

```bash
# Debian / Ubuntu
sudo apt install python3 python3-pip mafft fasttree iqtree

# Arch (AUR: none of the three is in the official repositories)
yay -S mafft fasttree iqtree-bin

# any system, with conda
conda install -c bioconda mafft fasttree iqtree
```

Install Python dependencies and run:

```bash
pip install -r requirements.txt
streamlit run app.py
```

The app will open in your browser at `http://localhost:8501`. If a tool is
missing, the Phylogenetic Tree tab says which one and how to install it; the
other tabs are unaffected.

### Performance

Comparing one sequence against a few thousand references with the Pairwise
method is the heavy part of the application. It runs on several cores
(`os.cpu_count() - 1`, capped at 8), which takes it from about 55 s to about
9 s per sequence on a 16-core machine. Set `SGG_WORKERS=1` to force the old
sequential behaviour, or `SGG_WORKERS=<n>` to pick the number of processes.

---


## References

- Dimitrov et al. (2019) - Updated unified phylogenetic classification system and revised
nomenclature for Newcastle disease virus, https://doi.org/10.1016/j.meegid.2019.103917 

- Wang et al. (2017) - Comprehensive analysis of amino acid sequence diversity at the F protein cleavage site of Newcastle disease virus in fusogenic activity, https://doi.org/10.1371/journal.pone.0183923.

Tools used for alignment and tree construction:

- **MAFFT** - Katoh K, Standley DM. *MAFFT Multiple Sequence Alignment Software Version 7: Improvements in Performance and Usability.* Molecular Biology and Evolution, 30(4):772–780, 2013. https://doi.org/10.1093/molbev/mst010

- **FastTree** - Price MN, Dehal PS, Arkin AP. *FastTree 2 – Approximately Maximum-Likelihood Trees for Large Alignments.* PLOS ONE, 5(3):e9490, 2010. https://doi.org/10.1371/journal.pone.0009490

- **IQ-TREE2** - Minh BQ, Schmidt HA, Chernomor O, et al. *IQ-TREE 2: New Models and Efficient Methods for Phylogenetic Inference in the Genomic Era.* Molecular Biology and Evolution, 37(5):1530–1534, 2020. https://doi.org/10.1093/molbev/msaa015

These three tools are bundled in the Windows archive. They keep their own
licences, listed in [`third_party/README.md`](third_party/README.md) — this
project's MIT licence covers only its own code.

### Newcastle Disease Virus Dataset Citation

Dimitrov, K.M., Abolnik, C., Afonso, C.L., Albina, E., Bahl, J., Berg, M., Briand, F.X., Brown, I.H., Choi, K.S., Chvala, I., Diel, D.G., Durr, P.A., Ferreira, H.L., Fusaro, A., Gil, P., Goujgoulova, G.V., Grund, C., Hicks, J.T., Joannis, T.M., Kim Torchetti, M., Kolosov, S., Lambrecht, B., Lewis, N.S., Liu, H., Liu, H., McCullough, S., Miller, P.J., Monne, I., Muller, C.P., Munir, M., Reischak, D., Sabra, M., Samal, S.K., Servan de Almeida, R., Shittu, I., Snoeck, C.J., Suarez, D.L., Van Borm, S., Wang, Z., Wong, F.Y.K., 2019. Updated unified phylogenetic classification system and revised nomenclature for Newcastle disease virus. *Infect. Genet. Evol.*, 103917.
https://doi.org/10.1016/j.meegid.2019.103917

---

## Gallery

Screenshots of the bundled **Newcastle Disease Virus - F gene** entry (2,745 references).
The three queries are reference sequences mutated by 1.5-3 %, so the scores, motifs and
mutation counts below are real output.

### Analyze sequences

Each query is scored against every reference. The best genotype is reported with its average
and best match score, and with the number of references it was called on.

<img width="900" alt="Genotype identification" src="docs/screenshots/analyze-genotype.png" />

<br><br>

The cleavage region is translated and matched against the entry's motif table - this is what
the virulent / avirulent call is based on, and it is reported for all three reading frames.

<img width="900" alt="Pathogenicity analysis" src="docs/screenshots/analyze-pathogenicity.png" />

<br><br>

Every difference from the chosen reference is listed: transition or transversion, codon,
amino-acid change, and whether it falls inside the cleavage site. Exportable as CSV.

<img width="900" alt="Nucleotide mutation table" src="docs/screenshots/analyze-mutations.png" />

<details>
<summary><b>Also in this tab:</b> input form, similarity matrix, summary table</summary>

<br>

Paste a FASTA or upload a file, choose the similarity method and how many top matches to show.

<img width="900" alt="Input and configuration" src="docs/screenshots/analyze-input.png" />

<br><br>

When several sequences are submitted at once, they are also compared to each other.

<img width="700" alt="Similarity matrix between the input sequences" src="docs/screenshots/analyze-matrix.png" />

<br><br>

One row per query: genotype, coverage, assignment status, pathogenicity and cleavage motif.

<img width="900" alt="Summary table of all analysed sequences" src="docs/screenshots/analyze-summary.png" />

</details>

<br>

### Phylogenetic trees

MAFFT aligns the queries with their closest references, FastTree or IQ-TREE builds the tree.
Queries are coloured, and the path from each one to its nearest reference can be highlighted.

<img width="900" alt="Combined phylogenetic tree with the queries highlighted" src="docs/screenshots/tree-combined.png" />

<br>

### Database statistics

What the reference dataset actually contains, before trusting anything it says.

<img width="900" alt="Database statistics overview" src="docs/screenshots/stats-overview.png" />

<details>
<summary><b>Also in this tab:</b> years, hosts, countries, coverage health, pathogenicity</summary>

<br>

<img width="900" alt="Sequences by year, host distribution and top countries" src="docs/screenshots/stats-year-host-country.png" />

<br><br>

Genotypes with too few references to be called reliably are listed explicitly.

<img width="900" alt="Database coverage health" src="docs/screenshots/stats-coverage.png" />

<br><br>

Virulent / avirulent balance per genotype, and the distribution of cleavage motifs.

<img width="900" alt="Pathogenicity across genotypes and motif distribution" src="docs/screenshots/stats-pathogenicity.png" />

</details>

<br>

### Global distribution map

Heatmap of the selected genotypes, built from the country and region fields of the reference headers.

<img width="900" alt="Global distribution map" src="docs/screenshots/map-world.png" />

<details>
<summary><b>Also in this tab:</b> distribution report, breakdown by continent</summary>

<br>

<img width="900" alt="Genotype distribution report" src="docs/screenshots/map-report.png" />

<br><br>

<img width="900" alt="Genotype distribution by continent" src="docs/screenshots/map-continent.png" />

</details>

<br>

