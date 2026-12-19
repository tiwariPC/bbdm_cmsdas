# bbDM DAS Long Exercise

**Search for Dark Matter with b-jets and Missing Transverse Energy (bbDM) using CMS Run-2 data**

A teaching package for a CMS Data Analysis School (DAS) long exercise: a simplified version of the CMS bb + MET dark matter search (JHEP 02 (2025) 050), from NanoAOD to limits, using 2017 data (41.5 fb⁻¹).

## Overview

- **Topic**: pp → b b̄ + χ χ̄ (invisible dark matter), 2HDM+a benchmark
- **Signature**: two b-jets, large MET, no isolated leptons
- **Main backgrounds**: tt̄, Z(→νν)+jets, W+jets, single top
- **Tools**: Coffea / Awkward Array (analysis), CMS Combine (statistics)
- **Audience**: PhD students or early-stage researchers (basic Python, no Coffea/NanoAOD experience)

## Sessions

| Notebook | Content |
|---|---|
| `session1_intro_and_datasets.ipynb` | Dark matter at colliders, CMS and NanoAOD, loading events with Coffea, first plots, trigger OR |
| `session2_object_selection.ipynb` | Jet selection, DeepJet b-tagging, lepton identification, event selection |
| `session3_signal_region_analysis.ipynb` | Signal region and cutflow, data/MC scale factors, SR plots (recoil, cos θ*), yield tables, Z and Top control regions with data, the Coffea processor |
| `session4_systematics_fitting_limits.ipynb` | Nuisance parameters, Combine datacards, maximum-likelihood fit, goodness of fit, pulls and impacts, CLs upper limits for all mass points |

Each session ends with exercises. The worked solutions are in the hidden folder **`.solutions/`**: one notebook per session with only the exercises and their solutions (plus the setup cells they need); the theory and demonstrations are in the session notebooks.

SWAN/Jupyter does not show or open hidden folders. When the instructors release the solutions, make a visible copy from a terminal in the project folder and open the notebooks from `solutions/`:

```bash
cp -r .solutions solutions
```

## Folder structure

```
bbdm_cmsdas/
├── session1_intro_and_datasets.ipynb
├── session2_object_selection.ipynb
├── session3_signal_region_analysis.ipynb
├── session4_systematics_fitting_limits.ipynb
├── .solutions/                    # hidden: solutions_session{1..4}.ipynb, exercises + worked solutions
├── config/
│   ├── datasets_2017.py           # dataset paths, trigger list, golden JSON, merge rules
│   ├── datasets_2017_full.yaml    # all files (full analysis)
│   ├── datasets_2017_short.yaml   # one file per dataset (notebooks)
│   ├── notebook_utils.py          # shared notebook helpers (loading, stacked plots with ratio)
│   ├── plot_pkl_variables.py      # plots every histogram of an output pickle
│   ├── cms_display.py             # CMS event display in a notebook
│   └── Cert_*_JSON*.txt           # 2017 golden JSON for data lumi filtering
├── processor/
│   ├── bbdm_processor.py          # Coffea processor: selections (SR + 4 CRs) and histograms
│   └── corrections.py             # data/MC scale factors (pileup, b-tag, lepton ID/iso)
├── run_analysis.py                # runs the processor on one file per dataset or all files (--full)
├── condor/                        # one HTCondor job per dataset + merging (see condor/README.md)
├── scripts/
│   ├── make_combine_datacards.py  # one Combine datacard per signal mass point
│   └── plot_combine_limits.py     # limit vs mass point plot from Combine outputs
├── output/
│   ├── output_2017_full.pkl       # full 2017 processor output (input of Session 4)
│   ├── output_2017_short.pkl      # output of the Session 3 notebook (one file per dataset)
│   ├── combine_cards/             # datacards + run_combine_all.sh
│   └── combine_plots/             # limit plot
├── datasets/dataset_guide.md      # how to find the NanoAOD samples
└── figures/                       # figures used in the notebooks
```

## Getting started

Clone the repository into your SWAN projects area on EOS, `/eos/user/<first letter of your username>/<username>/SWAN_projects/`:

```bash
git clone https://github.com/tiwariPC/bbdm_cmsdas.git
```

### On CERN SWAN (recommended)

1. Go to [https://swan.cern.ch](https://swan.cern.ch/hub/home).
2. Under *Software stack* choose **`LCG_105a`**.
3. Select **4 CPUs and 16 GB memory**, then *Start new session*.
4. Open the `bbdm_cmsdas` project and start with Session 1.

### On lxplus

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_105_swan/x86_64-el9-gcc13-opt/setup.sh
```

This provides the same packages as SWAN (coffea 0.7, awkward 1.10, correctionlib, ROOT). Run the notebooks with Jupyter, or `run_analysis.py` and the scripts from the command line.

### CMS Combine (Session 4)

The statistical analysis needs **CMS Combine** in a CMSSW environment on lxplus; it is not available on SWAN. The installation commands are in Session 4 and in the [Combine documentation](https://cms-analysis.github.io/HiggsAnalysis-CombinedLimit/). The notebook builds the datacards and reads the Combine output files; the `combine` commands are run in a terminal.

## Running the full analysis

The notebooks use one file per dataset. The full analysis runs the same processor on all files:

```bash
python run_analysis.py --full               # all files, locally
python run_analysis.py --full --apply-sf    # same, with data/MC scale factors on MC
```

or on HTCondor, one job per dataset (see `condor/README.md`). The output is `output/output_2017_full.pkl` with MC normalised to σ·L/N_gen and the datasets merged into physics groups (`data_MET`, `data_SingleElectron`, `ZJets`, `Top`, …, one `signal_mA600_ma*_mchi1` key per mass point).

Then, for the limits (Session 4):

```bash
python scripts/make_combine_datacards.py --input output/output_2017_full.pkl --output-dir output/combine_cards
bash output/combine_cards/run_combine_all.sh            # in a CMSSW shell with Combine
python scripts/plot_combine_limits.py --combine-dir output/combine_cards --output output/combine_plots/limits_all_masspoints.png
```

### Data/MC scale factors

`processor/corrections.py` reads the official CMS POG correction files (correctionlib, from `/cvmfs/cms.cern.ch/rsync/cms-nanoAOD/jsonpog-integration/POG`; override with `BBDM_POG_DIR`):

- **pileup** and **b-tagging** (DeepJet medium WP, fixed-WP method 1a) in all regions,
- **electron ID** and **muon ID + isolation** in the electron / muon control regions.

They are off by default (`bbDMProcessor(apply_scale_factors=False)`); enable them with `--apply-sf`. The samples are 2017 pre-UL (94X) NanoAOD while the POG files are for 2017 UL, so this is an approximation suitable for the exercise. Trigger SFs are not included.

### Certified lumisections (golden JSON) for data

`run_analysis.py` filters **only collision data** (never MC or signal) to CMS-certified `(run, luminosityBlock)` pairs **before** the trigger step, using by default:

- `config/Cert_294927-306462_13TeV_EOY2017ReReco_Collisions17_JSON_v1.txt`

If that file is missing, data are processed without lumi masking (a warning is printed). Override the path with the environment variable `BBDM_GOLDEN_JSON` or `python run_analysis.py --golden-json /path/to/cert.json`. Use `--no-golden-json` only for debugging.

Official files: [CMS luminosity / certification](https://twiki.cern.ch/twiki/bin/view/CMSPublic/LuminosityCMS).
