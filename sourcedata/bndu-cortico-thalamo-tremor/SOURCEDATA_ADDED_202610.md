# Original release files added to sourcedata/ (2026-10)

Added in the sourcedata completion pass of 2026-10: 30 files, 0.90 GB.

- The 30 FieldTrip epoch files ftData_hf_DBS.mat / ftData_no_DBS.mat of the 15 patient folders (0.90 GB): 2 s epochs and Welch spectra the authors computed from the raw recordings (struct fields fs, label, trial, time, psd_pwelch, fre_pwelch; no cfg/path fields). Stored next to the raw recordings already in this folder.

Changes for privacy:

- MAT header 'Created on' day set to 01 in 30 files (fixed-length edit; data bytes unchanged); date strings inside the files set to day 01 in 0 files.

Before upload every added file passed the campaign privacy gate (file names, text, MAT headers and strings, zip member names and text members: no day-of-month other than 01, no names or identifiers).
