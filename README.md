# audiovisual-RSS-pipeline
A pipeline based on MATLAB Fieldtrip to analyse EEG and memory accuracy data collected during audiovisual Rhythmic Sensory Stimulation.
It is based on work by Danying Wang et al. (Current Biology, 2023), extended by Laura Hainke, Eleonora Marcantoni, and Viktor Neumaier, under the supervision of Simon Hanslmayr.

The pipeline is used to process EEG and memory accuracy data acquired during audiovisual stimulation, after these data have been preprocessed (cleaned). 
The pipeline contains the following steps: 
	1) creates subject-specific headmodels; 
	2) source-localizes unimodal visual and auditory EEG sources; 
	3) source-reconstructs multimodal EEG time-series data at the visual and auditory sources; 
	4) backsorts the trials based on the trial-level phase offsets between auditory and visual EEG time-series.
The resulting derivative EEG and behavioural data can be used for statistical analyses.

This pipeline deliberately does not contain the EEG preprocessing and statistics scripts, as every lab tends to have its own preprocessing pipeline, and statistical analyses vary by experiment design.
However, upon publication of the respective papers, we will point the user to two open-source repositories that use this pipeline, as the preprocessing and statistics scripts published there may serve as an example.

# Pipeline overview
[Supplement-Headmodel.tiff](https://github.com/user-attachments/files/29676720/Supplement-Headmodel.tiff)
[Supplement-Unimodal.tiff](https://github.com/user-attachments/files/29676722/Supplement-Unimodal.tiff)
[Supplement-Multimodal.tiff](https://github.com/user-attachments/files/29676724/Supplement-Multimodal.tiff)
Credits: Danying Wang & Viktor Neumaier 

# Prerequisites
- The pipeline requires **MATLAB** with the following toolboxes installed:
  - [Signal Processing Toolbox](https://www.mathworks.com/products/signal.html)
  - [Statistics and Machine Learning Toolbox](https://www.mathworks.com/products/statistics.html)
  - [Bioinformatics Toolbox](https://www.mathworks.com/products/bioinfo.html)

- You also need **FieldTrip**, ideally the **newest version**:
  - [FieldTrip toolbox](https://www.fieldtriptoolbox.org/)

- If you are working on **macOS**, please be aware of potential `mex` compatibility issues:
  - [FieldTrip FAQ: mex files on macOS](https://www.fieldtriptoolbox.org/faq/matlab/mex_osx/)

# Inputs
Three files per subject are required to use this pipeline:
	1) A .pos file obtained from a Polhemus system, containing the subject's digitized electrode positions.
	2) A .mat file containing the preprocessed, epoched data from all *unimodal* trials. 
	3) A .mat file containing the preprocessed, epoched data from all *multimodal encoding* trials. 
	
The .mat files containing unimodal or multimodal data should contain one variable named preproc_data, which is a struct in Fieldtrip format containing the EEG data.
A specific requirement of the present pipeline beyond the Fieldtrip struct fields is a field called "trialinfo". This is a cell with one struct per trial:
	- The trial struct for the unimodal data contains the fields "condition" (numeric; assign one number per unimodal condition) and "trialnum" (numeric). 
	- The trial struct for the multimodal data contains the fields "trialnum" (numeric), "phase" (numeric: 0/90/180/270), "sme" (boolean; stands for "subsequent memory effect"; whether a video-sound association was later correctly, 1, or incorrectly, 0, recalled).
For reference, the open-access data from Hainke, Neumaier et al. (in prep) will be linked to here shortly.

# Core scripts

## 0) main.m
This pipeline uses a main.m script, which is the only script the user needs to run. There, the user first defines the experiment variables such as stimulation frequencies, filter frequencies, folder paths, etc. Then, in the last section of this script, the user can call each the core analysis functions, each reflecting a key step of the pipeline, as described next.

## 1) create_subject_headmodels.m 
Computes a subject-specific leadfield using FieldTrip's default MRI and BEM templates (no individual MRI scans required). 
Reads digitized electrode positions (e.g., from a Polhemus Fastrack), excludes any electrodes flagged in exceptions.digitize, and aligns each subject's electrodes to the template anatomy interactively. 
This function creates an electrode structure aligned to the headmodel and the subject leadfield for source reconstruction.

## 2) source_reconstruct_unimodal.m
Reconstructs EEG responses to unimodal auditory and visual stimulation at the source level, computing evoked power and inter-trial phase coherence (ITPC).

## 3) extract_unimodal_group_peak_voxels.m
Grand-averages the unimodal source maps across subjects and identifies group-level peak voxels for each sensory ROI (visual, auditory left, auditory right). 
The user is required to visually inspect and confirm the peak voxels. These voxels are then used in the subsequent multimodal reconstruction step.

## 4) source_reconstruct_multimodal.m
This step applies LCMV beamforming to multimodal encoding data at the three ROIs identified in voxel_table. 
After computing the spatial filters, the user inspects filter topoplots and source time courses and manually flips the sign of any filters pointing in the wrong direction.

## 5) backsort_trials_by_phase.m
Estimates the true audiovisual phase difference at the frequency of interest for each trial by bandpass-filtering the source time series and computing the Hilbert phase angle within a defined time window. 
Trials are reassigned into four phase bins (0°, 90°, 180°, 270°). Group-level ERPs, phase distributions, and accuracy trends are plotted, and permutation tests estimate the variability of accuracy across bins.

Steps 1, 3, and 4 require interactive user input (e.g., electrode alignment, peak voxel confirmation, sign flipping). Step 2 and 5 can run unattended in the background.

# Further development
By reworking the analysis code used in Wang et al. (2023), we intended to improve the readability and generalizability of the pipeline to other similar experiments. Nevertheless, there are several features we would like to implement in the future. 
This includes allowing for different unimodal and multimodal stimulation frequencies, or condition comparisons beyond the traditional 90/170 and 0/180 bins. To this end, we encourage the community to contribute to this pipeline by raising issues or submitting pull requests.
