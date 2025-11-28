# On the Impact of Mutual Coupling in Intelligent Reflecting Surfaces vs. Decode-and-Forward Relaying

## Overview

This repository provides MATLAB code and figure-generation scripts for the performance analysis of **Intelligent Reflecting Surfaces (IRS)** versus **Decode-and-Forward (DF) relaying** in wireless systems, with a focus on practical IRS implementations including the effect of **mutual coupling** between RIS elements.

This work reproduces and extends results from:
> Emil Björnson, Özgecan Özdogan, Erik G. Larsson,  
> "Intelligent Reflecting Surface vs. Decode-and-Forward: How Large Surfaces Are Needed to Beat Relaying?"  
> _IEEE Wireless Communications Letters_, 2020.  
> [arXiv:1906.03949](https://arxiv.org/abs/1906.03949)

## 🚀 Features

- **Analytical and numerical comparisons:** SISO, DF relay, and IRS-aided communication.
- **Practical RIS modeling:** Includes array gain degradation due to mutual coupling.
- **Customizable parameters:** Number of IRS elements, coupling strength (`gamma`), geometry, and circuit powers.
- **Figures matching the paper:** Transmit power vs distance, energy efficiency vs rate, and more.
- **Ready to Run:** Documented scripts and helper functions for MATLAB.

## 📂 Repository Structure

```
.
├── README.md                      # This file
├── On_the_Impact_of_Mutual_Coupling_in_Intelligent_Reflecting_Surfaces__vs_Decode_and_Forward_Relaying.pdf
├── simulateFigure4_coupling.m     # Script: Tx Power vs Distance (multi-gamma, multi-N)
├── simulateFigure5_coupling.m     # Script: EE vs Rate (multi-gamma)
├── couplingMatrix.m               # Construct a mutual coupling mixing matrix M for a square RIS
├── effectiveRISGain.m             # Compute coherent combining gain under coupling
├── effectiveRISGainCircuit.m      # Circuit-based coupled RIS gain computation
└── refcoefficient.m               # Approximate reflection coefficient magnitude-phase from capacitance
```

## 🔧 Requirements

- MATLAB (R2018a or later recommended)
- No external toolboxes required

## 🛠️ Usage

1. **Clone this repository:**
   ```bash
   git clone https://github.com/yourusername/IRS-relaying-mutual-coupling.git
   cd IRS-relaying-mutual-coupling
   ```

2. **Run simulations in MATLAB:**
   - Execute `simulateFigure4_coupling.m` for transmit power analysis vs distance.
   - Execute `simulateFigure5_coupling.m` for energy efficiency vs rate plots.
   - Modify parameters (e.g., number of elements, coupling strength) as needed in the scripts.

3. **View and save output figures:**
   - Figures will be displayed and can be saved in the `figures/` directory.

## 📝 Citing This Work

If you use this code for research or publication, please cite:

```
@article{bjornson2019intelligent,
  author = {Emil Bj{\"o}rnson and {\"O}zgecan {\"O}zdogan and Erik G. Larsson},
  title = {Intelligent Reflecting Surface vs. Decode-and-Forward: How Large Surfaces Are Needed to Beat Relaying?},
  journal = {IEEE Wireless Communications Letters},
  year = {2020},
  note = {Available: \url{https://arxiv.org/abs/1906.03949}}
}
```

## 🔑 License

This repository is provided under the MIT License.

## 🤝 Acknowledgment

This repository and its extensions are inspired by and build directly on the open research and MATLAB resources provided by Emil Björnson and collaborators. We gratefully acknowledge their contributions and guidance through publicly available simulation code and foundational publications.

## 📬 Contact

For support or inquiries, please reach out via:  
- **Email**: guantero.marvin21@gmail.com
