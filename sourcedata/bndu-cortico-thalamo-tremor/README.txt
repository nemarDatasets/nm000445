Title 
Bilateral recordings of EEGs, LFPs, and tremor in people with essential tremor under DBS-OFF and DBS-ON conditions

Creators: Shenghong He and Huiling Tan 

Description 
Task: 
Continuous DBS: Each participant was asked to maintain a tremor-provoking posture such as raising both arms to shoulder level with flexed elbows and the fingers of both hands pointing to the centre while sitting. The task was repeated in 6–8 blocks. Each block involved holding the tremor?provoking posture for approximately 30?s, followed by 30?s rest. The task was repeated in both DBS-OFF and DBS-ON conditions. Data were collected from in total 15 participants (raw data were shared for 12 participants, while data for the remaining three were not shared due to ethical considerations). 
Data:  
1) Raw data. Raw data are in directories numbered ‘0001’ to ‘0015’. In each you will find two ‘.mat’ files for the raw data in DBS-OFF and DBS-ON conditions. The same data in the format of ‘.smr’, that can be visualised in Spike2, are also provided. 
Data structure. Each raw data file contains six variables, including ‘FileName’, sampling rate (‘SR’), channel names (‘WvTits’), data matrix (‘WvData’), markers (‘markerData’, values 2 and 3 indicate the start and end of each posture holding block), and marker timestamps (‘markerTime’, timestamps for the corresponding marker values in ‘markerData’). 
2) Processed data. There are three processed ‘.mat’ files, including: 
‘myTable_2023_09_01.mat’ contains trial-by-trial results, that can be used to generate the figures and tables in the published paper (He et al., 2025, Brain).
3) MATLAB Code.  The main code file is ‘Cortico_thalamic_tremor_circuit_DBS.m’. Others are functioning files, code to convert ‘SMR’ format to ‘mat’ format, spike2 library files, and pre-processed results. With the provided raw and/or processed data, results in all figures and tables of the paper should be able to be reproduced.

Funding  

Medical Research Council Grants (MC_UU_00003/2)
Medical Research Council Grants (MR/R020418/1)
Medical Research Council Grants (MR/X023141/1)
National Institute for Health Research Oxford Biomedical Research Centre
Guarantors of Brain.


Copyright years
2025-2026


License:

CC BY-SA 4


First published in:
He S, West TO, Plazas FR, Wehmeyer L, Pogosyan A, Deli A, Wiest C, Herz DM, Simpson TG, Andrade P, Baig F, Hart MG, Morgante F, FitzGerald JJ, Barbe MT, Visser-Vandewalle V, Green AL, Pereira EA, Cagnan H, Tan H.

Cortico-thalamic tremor circuits and their associations with deep brain stimulation effects in essential tremor

2025. Brain.


