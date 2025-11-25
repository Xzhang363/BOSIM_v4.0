# BOSIM: Basic Optical Switching Integration Model

Electro-optical co-simulation platform for silicon photonic switches. SPICE-compatible framework for PN/PIN/MIS phase shifters with transient and steady-state analysis.

**Version 4.0** (Nov. 2025) | Maintained by AI System Lab, HKUST(GZ)

> **Note**: This open-source release includes **transient and steady-state simulation** capabilities. Advanced features (Thermal Effect, Process Variation, Monte-Carlo Simulation and Design Space Exploration) are available in the full version.

## Features

- **Core simulation modes**: Transient dynamics and steady-state sweeps for electro-optical analysis
- **Full-stack integration**: Electrical drivers + optical devices (MR/MZI)
- **Validated device libraries**: Parameters extracted from Intel, Bell Labs, IBM, Cornell, PETRA, ETRI, CAS, HKUST publications
- **Automated outputs**: Waveforms, spectra, eye diagrams in `data/temp/output/`

**Open-source scope**: This release focuses on transient and steady-state simulation. For Thermal Effect, Process Variation, Monte-Carlo Simulation and Design Space Exploration, please contact the maintainers.

## Quick Start

Get up and running in 3 steps:

```bash
# 1. Install dependencies
conda create -n bosim python=3.11 && conda activate bosim
pip install -r requirements.txt

# 2. Setup configuration (choose one device type)
chmod +x switch_data.sh
./switch_data.sh PN-MR

# 3. Run simulation
python -c "from BOSIM import BOSIM; bosim = BOSIM(); bosim.MR.modulator(); bosim.MR.eyediagram()"
```

Results will be in `data/temp/output/`.

## Installation

**Requirements**: Python 3.11 (recommended), Linux/macOS

> **Note**: BOSIM works best with Python 3.11. Other versions may have compatibility issues.

**Standard installation**:
```bash
git clone https://github.com/Xzhang363/BOSIM.git
cd BOSIM
conda create -n bosim python=3.11
conda activate bosim
pip install -r requirements.txt
```

**Optional dependencies**: FEniCS + mshr for regenerating impulse matrices (advanced users)

## Configuration Management

### Quick Configuration Switch

Use `switch_data.sh` to quickly switch between device configurations:

```bash
./switch_data.sh PN-MR    # PN-junction microring
./switch_data.sh PIN-MR   # PIN-junction microring  
./switch_data.sh PN-MZI   # PN-junction Mach-Zehnder
./switch_data.sh PIN-MZI  # PIN-junction Mach-Zehnder
```

This automatically:
- Links the selected configuration to `data/temp/`
- Sets up electrical (PN/PIN.config) and optical (MR/MZ.config) parameters
- Prepares BOSIM.config for simulation

### Configuration Files

Three config files control simulation behavior:

- **BOSIM.config**: Analysis mode (transient/steady), plotting options, impulse matrix regeneration
- **PN/PIN.config**: Electrical domain (doping, bias, PRBS patterns)
- **MR/MZ.config**: Optical domain (waveguide stack, coupling, path lengths)

See `Global_dict.py` for parameter mapping and `BOSIMManual_v3.pdf` §6 for details.

## Repository Structure

```
├── BOSIM.py              # Main entry point
├── Demo.py / Demo_*.ipynb # Example notebooks
├── lib_E/                # Electrical models (PN/PIN/SPICE)
├── lib_O/                # Optical models (MR/MZI/PhaseShifter/MMI/Coupler)
├── data/
│   ├── MR/, MZ/          # Reference configs by foundry/design
│   └── temp/             # Active workspace (your configs + outputs)
├── measure.py            # Analysis tools (waveform/spectrum/eye diagram)
├── eyediagram/           # Visualization engine
├── Global_Var.py         # Configuration parser
└── BOSIMManual_v3.pdf    # Complete documentation
```

## Usage

### Microring Modulator (MR)

Switch to MR configuration and run analysis:

```bash
./switch_data.sh PN-MR  # or PIN-MR
```

```python
from BOSIM import BOSIM
bosim = BOSIM()
bosim.schematic()  # Optional: visualize device structure

# Complete characterization
bosim.MR.modulator()   # Solve electro-optical stack
bosim.MR.waveform()    # Plot electrical drive + optical response
bosim.MR.eyediagram()  # Generate eye diagram with Q-factor
bosim.MR.spectrum()    # Wavelength sweep at different voltages
```

**Output files** (in `data/temp/output/`):
- `eyediagram_*.pdf` - Eye diagram analysis
- `MR-Transmission_*.pdf` - Drop/through port transmission spectra

**Example outputs**:

<p align="center">
  <img src="docs/image/MR/structure-MR_0000.png" alt="MR Schematic" width="30%"/>
  <br>
  <em>Figure 1: Microring modulator device structure</em>
</p>

<p align="center">
  <img src="docs/image/MR/structure-PN-horz_0000.png" alt="PN Junction" width="30%"/>
  <br>
  <em>Figure 2: Horizontal PN junction cross-section</em>
</p>

<p align="center">
  <img src="docs/image/MR/MR-risefall_0000.png" alt="MR Waveform" width="30%"/>
  <br>
  <em>Figure 3: Electrical drive and optical response waveforms</em>
</p>

<p align="center">
  <img src="docs/image/MR/eyediagram_0000.png" alt="MR Eye Diagram" width="30%"/>
  <br>
  <em>Figure 4: Eye diagram with Q-factor analysis</em>
</p>

<p align="center">
  <img src="docs/image/MR/MR-Transmission_0000.png" alt="MR Transmission" width="30%"/>
  <br>
  <em>Figure 5: Drop and through port transmission spectra</em>
</p>

### Mach-Zehnder Interferometer (MZI)

Switch to MZI configuration:

```bash
./switch_data.sh PN-MZI  # or PIN-MZI
```

Run complete analysis with a single command:

```python
from BOSIM import BOSIM
bosim = BOSIM()
bosim.MZI.modulator()  # Complete electro-optical analysis (waveform, eye diagram, spectrum)
```

**Output files** (in `data/temp/output/`):
- `eyediagram_*.pdf` - Eye diagram analysis
- `MZI-Transmission_*.pdf` - Bar/cross port transmission spectra

**Example outputs**:

<p align="center">
  <img src="docs/image/MZI/structure-MZ_0000.png" alt="MZI Schematic" width="30%"/>
  <br>
  <em>Figure 6: Mach-Zehnder interferometer device structure</em>
</p>

<p align="center">
  <img src="docs/image/MZI/structure-PN-horz_0000.png" alt="PN Junction" width="30%"/>
  <br>
  <em>Figure 7: Horizontal PN junction cross-section</em>
</p>

<p align="center">
  <img src="docs/image/MZI/measure_plot_risefall_0000.png" alt="MZI Waveform" width="30%"/>
  <br>
  <em>Figure 8: Electrical drive and optical response waveforms</em>
</p>

<p align="center">
  <img src="docs/image/MZI/eyediagram_0000.png" alt="MZI Eye Diagram" width="30%"/>
  <br>
  <em>Figure 9: Eye diagram with Q-factor analysis</em>
</p>

<p align="center">
  <img src="docs/image/MZI/MZ-Transmission_0000.png" alt="MZI Transmission" width="30%"/>
  <br>
  <em>Figure 10: Bar and cross port transmission spectra</em>
</p>

### Steady-State Analysis

For fast parameter exploration without time-domain simulation:

1. Set `Analysis State: steady` in `data/temp/BOSIM.config`
2. Run steady-state sweep:

```python
bosim.MR.switch()   # For microring
bosim.MZI.switch()  # For Mach-Zehnder
```

This performs voltage/wavelength sweeps without transient overhead (10× faster).

## Applications

- **Data transmission**: High-speed modulator characterization (10+ Gbps)
- **Device research**: MZI/MR topology validation before tape-out
- **Educational use**: Learn electro-optical device physics and simulation

_Note: Advanced applications (Thermal Effect, Process Variation, Monte-Carlo Simulation and Design Space Exploration) require full version._

## Troubleshooting

**Config changes not applied?**
```python
import importlib, Global_Var as g
importlib.reload(g); g.init()
```

**Slow simulation?** Set `EIM_regenerate: no` after first run (10× speedup).

**Eye diagram errors?** Requires NumPy < 2.0 for `plot_eyediagram_std` compatibility.

## Documentation

See `BOSIMManual_v3.pdf` for:
- Theoretical background
- Validation data
- Complete parameter reference
- Advanced examples

## License

BSD-3-Clause. Copyright (c) 2016–2025 HKUST and HKUST(GZ). 

Originally developed at HKUST, currently maintained by AI System Lab at HKUST(GZ). See `LICENSE` file for full terms.

## Contributing

Contributions welcome! Submit pull requests with:
- ASCII-only code
- Concise comments
- Test coverage (if applicable)

## References

Device parameters validated against peer-reviewed publications from Intel, Bell Labs, IBM, Cornell, PETRA, ETRI, CAS, and HKUST (2004-2018). Full bibliography in `BOSIMManual_v3.pdf` pp. 18-19.
