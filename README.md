# CHAO: Continuous Hidden Antigen Optimizer

CHAO screens de novo designed proteins for MHC-I presentation liabilities, so they can be caught while a design is still cheap to change.

**[Demo](https://chaofinaldeck.vercel.app/)** (slides and a recorded workbench run) · **[Paper (PDF)](https://chaofinaldeck.vercel.app/chao-paper.pdf)** · **[Full write-up](docs/SUNDIAL_WRITEUP.md)**

## The problem

A typical design campaign (RFdiffusion, ProteinMPNN, AlphaFold) can leave thousands of candidates that fold and bind on paper. None of those steps ask what happens when a human cell makes the protein, cuts it into peptides, and displays them on MHC-I, where T cells can see them.

This matters most for proteins expressed inside cells from a plasmid, mRNA, or viral vector. CHAO gives those campaigns a fast way to flag risky regions before wet-lab and animal work.

## What it does

Given a protein sequence, CHAO scores every overlapping 9-residue window for HLA-A\*02:01 and keeps each step as a separate field:

| Step | Question | Source |
| --- | --- | --- |
| Cleavage | Would the proteasome cut this peptide out? | Chao1 N- and C-terminal heads |
| TAP transport | Would it reach the ER? | Chao1 TAP head, with uncertainty |
| Binding (BA) | Would it bind MHC-I, and at what predicted IC50? | NetMHCpan student |
| Presentation (EL) | Would it be presented at the cell surface? | NetMHCpan student |

All the heads share one frozen ESM-2 650M encoder. The student is a small network trained to reproduce NetMHCpan 4.1 on 160,012 unique peptides from 1,602 designed proteins in the Protein Design Archive. The workbench calls the combined model `chao2`.

For ranking, each window gets a pathway score, `S = EL^0.70 × (√(N × C))^0.30`, where N and C are the cleavage probabilities. A protein's score is the mean of its top five windows. The weights are a biological prior, not a fitted result.

## Results

All of these measure agreement with NetMHCpan, not with lab measurements.

| Test | Result |
| --- | --- |
| Held-out designed proteins, 5 folds with no shared 9-mers | Spearman 0.943 (EL), 0.948 (BA) |
| Finding strong binders, average precision | 0.820, versus 0.060 for the Chao1 MHC head it replaced |
| External set of 95 designed NY-ESO-1 peptides | Spearman 0.909 (EL), 0.898 (BA) |
| Screening flag, tuned to miss few strong binders | 95.0% recall at 43.9% precision |
| Scanning a 156-residue protein on a laptop CPU | 0.76 s, versus 10.34 s through the IEDB web API |

The speed comparison is local compute against a network call. A local NetMHCpan install would close most of that gap.

We also found that most flagged regions are hard to edit: 77.8% of predicted binder windows are buried in the protein's structure, so changing them risks breaking the fold.

Methods and caveats are in the [write-up](docs/SUNDIAL_WRITEUP.md), and the raw metrics are in [`Erbol Review/evidence/`](Erbol%20Review/evidence/).

## How it fits into a design campaign

```mermaid
flowchart LR
    A[Paperclip<br/>target evidence] --> B[Design spec<br/>and hotspots]
    B --> C[Proto on Modal<br/>RFdiffusion3, ProteinMPNN, AlphaFold2]
    C --> D[Structural checks]
    D --> E[CHAO<br/>MHC-I screen]
    E --> F[Workbench<br/>ranked, traceable report]
```

A LangGraph agent runs this flow and saves an artifact at each stage. It pauses for approval before using any GPU, and candidates with missing or failing structural metrics never reach screening. See [docs/ORCHESTRATION.md](docs/ORCHESTRATION.md).

**Status:** we generated 500 RFdiffusion3 backbones across PD-L1, KRAS, MYC, STAT3, and β-catenin. They have not yet been through ProteinMPNN, AlphaFold, or CHAO, so there is no complete end-to-end campaign result yet. See the [backbone report](results/rfd3_binders/report.md).

## Run it locally

You need Python 3.11–3.13, [uv](https://docs.astral.sh/uv/), and Node.js.

```bash
git clone https://github.com/Kakar13/re-agent-bio-hackathon.git
cd re-agent-bio-hackathon
uv sync --extra ml
cp .env.example .env        # add ANTHROPIC_API_KEY, and LANGSMITH_API_KEY for tracing
./scripts/run_workbench.sh
```

Open <http://localhost:3000>, choose **Load PDA example** or paste a sequence, and run the model. The trained heads are in the repo; the ESM-2 weights download on first use.

Literature search and protein generation also need Paperclip, Proto, and Modal accounts. See [docs/SETUP.md](docs/SETUP.md). The commands to rebuild the dataset, retrain the student, and rerun the benchmarks are in the [write-up](docs/SUNDIAL_WRITEUP.md#reproduce).

## Limits

- **It does not predict immunogenicity.** T-cell recognition, MHC-II, antibodies, and clinical outcomes are outside the model. A clean result does not mean a protein is safe.
- **It imitates NetMHCpan.** It can be faster to run, but these results do not show that it is more accurate. It still needs testing against measured HLA-A\*02:01 binding and immunopeptidomics data.
- **It covers one allele and one peptide length:** HLA-A\*02:01 and 9-mers.

## Repo layout

| Path | Contents |
| --- | --- |
| [`src/re_agent/e2e_pls/`](src/re_agent/e2e_pls/) | Model training, scoring, and experimental sequence steering |
| [`src/re_agent/immuno/`](src/re_agent/immuno/) | Screening pipeline, model adapters, and reports |
| [`src/re_agent/agent/`](src/re_agent/agent/) | LangGraph agent and tools |
| [`src/re_agent/design/`](src/re_agent/design/) | Design campaign planning and structural checks |
| [`workbench/`](workbench/) | Next.js interface |
| [`models/`](models/) | Trained heads and model cards |
| [`scripts/`](scripts/) | Dataset, training, benchmark, and launch scripts |
| [`deck/chao_final_deck/`](deck/chao_final_deck/) | Source for the demo site |

## Team

Vikas Kakar ([@Kakar13](https://github.com/Kakar13)), Kevin Elkin ([@Kelkin97](https://github.com/Kelkin97)), and Mihir Joshi.

Built at the [re:AGENT](https://luma.com/g6org075) hackathon in August 2026, with tools and support from our [sponsors](SPONSORS.md). Released under the [MIT License](LICENSE).
