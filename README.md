# Hopf Whole-Brain Modeling for Alzheimer's Disease

![MATLAB](https://img.shields.io/badge/MATLAB-R2020a+-orange?style=flat&logo=mathworks)
![Python](https://img.shields.io/badge/Python-3.8+-blue?style=flat&logo=python&logoColor=white)
![License](https://img.shields.io/badge/License-MIT-green?style=flat)
![Neuroscience](https://img.shields.io/badge/Neuroscience-fMRI-purple?style=flat)
![Alzheimer's](https://img.shields.io/badge/Disease-Alzheimer's-red?style=flat)

A generative whole-brain modeling framework based on coupled Hopf oscillators to study the breakdown of temporal asymmetry and hierarchical information processing in Alzheimer's disease.

## Overview

Alzheimer's disease (AD) progressively disrupts the brain's intrinsic functional organization. This framework quantifies the loss of irreversibility in empirical fMRI time series and examines its mechanistic origin using a generative whole-brain model. By fitting both functional connectivity and arrow-of-time asymmetry, we extract individualized **Generative Effective Connectivity (GEC)** profiles that reflect directional interactions between brain regions.

### Key Findings

- Systematic degradation of temporal asymmetry in AD, particularly within the **default mode**, **salience**, and **limbic** networks
- Frontal hubs lose their driver status as the disease progresses, while posterior cortices gain dominant outflow (posterior shift in causal hierarchy)
- Changes emerge only when irreversibility constraints are incorporated during model optimization
- GEC matrices reveal spatially distinct asymmetry and trophic coherence patterns

## Project Structure

```
├── step_01_compute_f_diff.m      # Compute empirical frequency for each node/subject
├── step_02_ind_lin_hopf_opt.m    # Linear Hopf model optimization per subject
├── hopf_int.m                    # Hopf oscillator integration
├── NetworkwiseAsymmetry.m        # Within-network asymmetry analysis
├── WholeRegionAsym.m             # Whole-region asymmetry analysis
├── SpecificConnectionAsymmetry.m # Specific connection asymmetry analysis
├── GECprofilesAssymmetryDeco.m   # GEC-based asymmetry profiles
├── GECprofilesTropicDeco.m       # Trophic coherence analysis
├── brainimages.py                # Brain visualization (asymmetry)
├── brainimagesTropic.py          # Brain visualization (trophic)
├── data/
    ├── ADNI_AAL116/              # ADNI fMRI data (AAL116 parcellation)
    ├── SC_aal.mat                # Structural connectivity matrix
    └── SC_aal_processed4.mat     # Processed structural connectivity

```

## Requirements

### MATLAB
- MATLAB R2020a or later
- Signal Processing Toolbox
- Statistics and Machine Learning Toolbox

### Python
- Python 3.8+
- nilearn
- matplotlib
- numpy
- scipy

## Usage

### 1. Compute Empirical Frequencies
```matlab
run('step_01_compute_f_diff.m')
```

### 2. Optimize Hopf Model (GEC Estimation)
```matlab
run('step_02_ind_lin_hopf_opt.m')
```

### 3. Analyze Asymmetry
```matlab
run('NetworkwiseAsymmetry.m')      % Network-level analysis
run('WholeRegionAsym.m')           % Region-level analysis
run('SpecificConnectionAsymmetry.m') % Connection-level analysis
```

### 4. Generate Brain Visualizations
```bash
python brainimages.py
python brainimagesTropic.py
```

## References

### Code References

This project builds upon and is inspired by the following repositories:

- **Macro Motion Quartet**: [https://github.com/27-apizzuti/macro_MotionQuartet](https://github.com/27-apizzuti/macro_MotionQuartet)
- **Deco Lab**: [https://github.com/decolab](https://github.com/decolab)

### Methodological Reference

The whole-brain modeling approach and algorithm used in this project are based on:

```bibtex
@article{deco2024different,
  title={Different hierarchical reconfigurations in the brain by psilocybin and escitalopram for depression},
  author={Deco, Gustavo and Sanz Perl, Yonatan and Johnson, Samuel and Bourke, Niamh and Carhart-Harris, Robin L and Kringelbach, Morten L},
  journal={Nature Mental Health},
  volume={2},
  number={9},
  pages={1096--1110},
  year={2024},
  publisher={Nature Publishing Group US New York}
}
```

## Data

This project uses data from the **Alzheimer's Disease Neuroimaging Initiative (ADNI)**. The AAL116 atlas is used for brain parcellation.

## License

Please refer to the original repositories for licensing information.

## Contact

For questions about this implementation, please open an issue in this repository.
