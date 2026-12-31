[![DOI](https://img.shields.io/badge/DOI-10.82901%2Fnemar.nm000445-blue)](https://doi.org/10.82901/nemar.nm000445)

# Bilateral recordings of EEGs, LFPs, and tremor in people with essential tremor under DBS-OFF and DBS-ON conditions

This raw BIDS iEEG conversion contains 24 continuous recordings from 12 people with essential tremor (2.92 hours). Participants alternated seated rest with holding both arms raised and elbows flexed to provoke tremor. Each participant completed the task with deep brain stimulation off and with continuous stimulation on.

## Source

Shenghong He and Huiling Tan. *Bilateral recordings of EEGs, LFPs, and tremor in people with essential tremor under DBS-OFF and DBS-ON conditions*. University of Oxford, MRC Brain Network Dynamics Unit, 2025. [Dataset DOI 10.60964/bndu-kshc-a492](https://doi.org/10.60964/bndu-kshc-a492) · [Oxford archive record](https://data.mrc.ox.ac.uk/data-set/bilateral-recordings-eegs-lfps-and-tremor-people-essential-tremor-under-dbs-and-dbs). The source year identifies this release because the record has no separate version number.

The archive and this conversion use the [Creative Commons Attribution-ShareAlike 4.0 International licence](https://creativecommons.org/licenses/by-sa/4.0/) (CC-BY-SA-4.0). Please cite the dataset and He et al., [Cortico-thalamic tremor circuits and their associations with deep brain stimulation effects in essential tremor](https://doi.org/10.1093/brain/awae387), *Brain* 148 (2025), 2093–2107.

## Scope and conversion

The study enrolled 15 people. The archive README says the authors shared raw data for 12 and withheld raw recordings for three for ethical reasons. This conversion covers all 12 with shared raw data. Participant labels apply within this dataset.

**Overlap with nm001513.** Eight of the 12 participants are also in the public NEMAR dataset nm001513, *Local Field Potential (LFP) data recorded from externalized Essential Tremor DBS Patients during 3 upper-limb movement tasks*, and make up all of its eight participants. They are `sub-0001`, `sub-0003`, `sub-0004`, `sub-0005`, `sub-0006`, `sub-0012`, `sub-0014` and `sub-0015` here. Fifteen of the 24 recordings hold the same thalamic signals as posture recordings there: both conditions of these participants, except stimulation off of `sub-0001`. nm001513 has the authors' filtered signals only. This dataset has the raw signals with EEG, EMG and accelerometry. Do not treat the two datasets as independent when pooling data.

| Oxford source | BIDS representation |
| --- | --- |
| 12 raw `Posture_off.mat` exports | 12 `task-posture_acq-dbsoff` recordings with stimulation off |
| 12 raw `Posture_on.mat` exports | 12 `task-posture_acq-dbson` recordings with stimulation on |
| 24 Spike2 `.smr` counterparts | The same acquisitions. Their channel headers supplied units. |
| Processed epochs, analysis tables and MATLAB analysis code | Excluded from this raw conversion |

The current tree contains no native MATLAB or Spike2 files. The native files and accompanying text were removed from this copy in an earlier revision. Each converted recording has a BrainVision float32 signal file (`.eeg`), header (`.vhdr`), marker file (`.vmrk`), iEEG JSON sidecar, channel table and event table. The converter in `code/b3w12_convert_etb.py` writes the raw waveform arrays without additional filtering, resampling or re-referencing. The conversion report records the sample count and round-trip check for each recording.

## BIDS directory layout

The root participant table and dictionary describe the cohort. Each `sub-<label>/ieeg/` directory contains the two acquisitions, electrode tables and coordinate metadata. The recordings have 18 to 42 channels each. Use the corresponding `*_channels.tsv` and `*_events.tsv` for each acquisition and the shared `task-posture_events.json` for marker definitions. The light quality report in `derivatives/neuralreport/report.html` summarizes recording metadata and timelines.

## Signals and events

The study recorded bilateral thalamic local field potentials (DBS), scalp EEG, EMG and hand accelerometry. TMS International Porti recordings retain the acquisition rate of 2048 Hz (16 recordings), and Saga recordings retain 4096 Hz (8 recordings). The paper describes differential bipolar recording with Porti and monopolar recording against a common reference with Saga. The reference for individual single-contact Porti channels is unspecified. Electrode tables give hemisphere and study target. Coordinates are unavailable.

Four participants have different channel sets across conditions. Check channel names and case before pairing them. The channel tables mark all-zero channels as bad, and also `P8` in the stimulation-on recording of `sub-0011`, which is zero in 99.7% of its samples. Auxiliary channels include force and stimulation-control signals. The `Acl*` and `Acr*` channels (MISC) measure left and right hand accelerometer output in µV. Converting those voltages to acceleration would require sensor sensitivity. Four recordings have a separate REF channel. The miscellaneous count covers only MISC rows.

The event tables retain Spike2 marker values. According to the archive README, 2 starts a posture block and 3 ends it. The tables contain 654 recorded markers and 200 derived intervals. A 2 followed directly by a 3 defines a derived `posture_hold` interval. Codes 0 and 1 have no documented meaning. The BrainVision marker files mark the start of each recording without a timestamp.

## Ethics

He et al., [Materials and methods, Human subjects and experimental protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC12129747/) state the following.

> The study was approved by the local ethics committees, and all participants provided their informed written consent according to the Declaration of Helsinki.
