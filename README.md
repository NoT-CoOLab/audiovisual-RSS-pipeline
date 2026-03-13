# audiovisual-RSS-pipeline
A pipeline based on MATLAB Fieldtrip to analyse EEG and memory accuracy data collected during audiovisual Rhythmic Sensory Stimulation.
It is based on work by Danying Wang et al. (Current Biology, 2023), extended by Viktor Neumaier, Eleonora Marcantoni, and Laura Hainke, under the supervision of Simon Hanslmayr.

--- 
# Pipeline overview
![Pipeline overview](pipeline_diagram.jpg)

# Prerequisites

- The pipeline requires **MATLAB** with the following toolboxes installed:
  - [Signal Processing Toolbox](https://www.mathworks.com/products/signal.html)
  - [Statistics and Machine Learning Toolbox](https://www.mathworks.com/products/statistics.html)
  - [Bioinformatics Toolbox](https://www.mathworks.com/products/bioinfo.html)

- You also need **FieldTrip**, ideally the **newest version**:
  - [FieldTrip toolbox](https://www.fieldtriptoolbox.org/)

- If you are working on **macOS**, please be aware of potential `mex` compatibility issues:
  - [FieldTrip FAQ: mex files on macOS](https://www.fieldtriptoolbox.org/faq/matlab/mex_osx/)
