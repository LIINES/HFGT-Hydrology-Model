# HFGT-Hydrology-Model

Data and code for: **An Introduction to Model-Based Systems Engineering and Hetero-functional Graph Theory for Hydrological Systems of Systems** (Harris, Naderi, Ghorbanichemazkati, Little and Farid).

The repository reproduces the three illustrative examples in the paper:

| Example | System | What it demonstrates |
|---|---|---|
| 1 | Lake 1 → River Segment 1 → Point 1 → River Segment 2 → Point 2 | The full workflow on the smallest system, verified against a continuous-time reference solution |
| 2 | Three lakes joined by four river segments and two points | Routing and mixing through a network |
| 3 | Example 2 plus three agricultural land segments | Adding a new element of the reference architecture (land) and nitrogen loading |

Each example differs from the previous one only by the elements it adds; shared elements have identical parameters.

## Repository layout

```
0-Data/
  0-RawData/XMLs/                       Instantiated architectures (HFGT toolbox v4.0.8 input)
  0-RawData/XMLs/toolbox-v4.7.6/        The same architectures in the input format of toolbox v4.7.6
  0-RawData/SysMLs/toolbox-v4.7.6/      The same architectures in SysML v2, converted with toolbox v4.7.6
  1-IntermediateData/HDF5s/             HFGT toolbox v4.0.8 output (incidence tensors and attributes)
  1-IntermediateData/IncidenceTensors/  Incidence matrices exported by the Julia scripts
  2-FinalData/LakeConcentrations/       Figures (sim1_results, sim2_results, sim3_results; PDF and PNG)
  2-FinalData/Results/                  Time series, parameter tables and the verification table (CSV)
  2-FinalData/ReferenceArchitecture/    SysML model (Magic Systems of Systems Architect, SysML v1)
1-Code/
  1-Simulation/load_simulation{1,2,3}.jl   Run one example end to end
  1-Simulation/verify.jl                   Verification for all examples and time steps
  1-Simulation/setup_simulation.jl         Shared code: build, spin up, simulate, report
  1-Simulation/0-ProcessRaw/               Read the HDF5 and build the model
  1-Simulation/1-SimulateDiscrete/         Discrete-time HFGT simulation and device models
  1-Simulation/2-SimulateDifferential/     Continuous-time reference solution (all examples)
  2-Visualization/plot_results.jl          Figures
hfgtToolbox-v4.0.8.zip            HFGT toolbox version used for the paper (MIT license)
Project.toml, Manifest.toml       Exact Julia package versions
```

## Requirements

- **Julia 1.12.4.** All package versions are pinned in `Manifest.toml`.
- **HFGT toolbox v4.0.8** (only needed to regenerate the HDF5 files, which are already included). It requires Python ≥ 3.10 with `scipy>=1.12` (for `scipy.sparse.diags_array`), `numpy`, `sparse`, `numba`, `dicttoxml`, `xmltodict`, `bsdf` and `oct2py`, plus GNU Octave for writing HDF5. It was run with Python 3.11, SciPy 1.14.1 and Octave. The `.python-version` file inside the toolbox (3.7.9) is out of date.

## Running the examples

```bash
cd HFGT-Hydrology-Model
julia --project=. -e 'using Pkg; Pkg.instantiate()'   # first time only
julia --project=.
```

```julia
include("1-Code/1-Simulation/load_simulation1.jl")
include("1-Code/1-Simulation/load_simulation2.jl")
include("1-Code/1-Simulation/load_simulation3.jl")
include("1-Code/1-Simulation/verify.jl")
include("1-Code/1-Simulation/check_receiving_water.jl")
```

Each example script spins the system up, simulates 52 weeks with a 1 h time step, solves the continuous-time reference, and prints its checks: model size and run time, spin-up years, water and nitrogen balance residuals, the smallest depth above any outlet, the difference from the continuous reference, and the range of depth and total nitrogen in every lake. It writes its figure to `0-Data/2-FinalData/LakeConcentrations/` and its time series and parameter table to `0-Data/2-FinalData/Results/`. `verify.jl` writes `0-Data/2-FinalData/Results/verification.csv`. `check_receiving_water.jl` reruns each example with a much larger starting storage in the receiving water and confirms that every other storage follows the same path and the discharge is unchanged (the receiving water is the only element not spun up).

## Model

The scripts implement the simplified HFNMCF of the paper (Eq. 14) as an explicit time-stepping simulation:

- **Outflow law (linear reservoir).** For every water transport capability, `U = ρ g R⁻¹ (M⁻)ᵀ A⁻¹ (Q − Q_min)`: the flow out of a buffer is the volume of water above its outlet divided by its response time `τ = R A / (ρ g)`. There is no maximum, minimum or elevation in the law; every outlet is assumed to drain freely.
- **Mixing.** Each nitrogen transport firing equals the water firing times the nitrogen concentration of the origin buffer. Mixing firings are zero.
- **Nonnegativity (Eq. 14i).** The scripts warn if ΔT is longer than the shortest response time (a sufficient, not necessary, condition), and stop at any time step in which a storage or firing is negative or a buffer falls below its threshold volume. No value is clipped, capped or reset.
- **Spin-up.** Initial storages come from repeating the annual inputs until the state at the start of the year changes by less than 0.1 %. In Examples 1 and 2, which have no nitrogen input, the lakes are then given their initial nitrogen concentrations.
- **Continuous reference.** `differential-solution.jl` writes the same physics element by element and solves it with an adaptive Runge–Kutta method (Tsit5, relative tolerance 10⁻⁹), which measures the time-discretization error of the HFGT simulation.

## Model inputs

All inputs are synthetic but scaled to published values:

- **Water input:** 1083 mm/yr precipitation (NOAA NCEI 1991–2020 climate normal, Blacksburg, VA), of which 40% is taken as net water input, with seasonal multipliers 1.6, 1.1, 0.4 and 0.9 for Jan–Mar, Apr–Jun, Jul–Sep and Oct–Dec. In Examples 1 and 2 each lake receives the net input of a contributing area 15, 25 and 20 times its surface area (`netprecipDA<k>`); in Example 3 that area, less the lake, is represented explicitly by the land segments.
- **Nitrogen load (Example 3):** Chesapeake Bay Program Phase 6 Watershed Model edge-of-stream total-nitrogen loads for full-season soybeans (31.09 kg/ha/yr), other agronomic crops (19.70) and pasture (13.20), applied 15/55/15/15% by season (code words `Nload_<landuse>`).
- **Lakes:** 30, 40 and 50 ha; 3.0, 4.0 and 3.5 m stored below the outlet; response time 20 days. Initial total nitrogen 1.2, 0.9 and 0.6 mg/L in Examples 1 and 2.
- **Land segments:** 420, 960 and 950 ha; 0.5 m stored below the outlet; response time 10 days.
- **Points:** Point 1 is the storage of a river reach (5 km × 20 m, 0.5 m below the outlet) with a response time of 4.6 h (length divided by 0.3 m/s). Point 2 is the receiving water downstream of the watershed outlet; it has no outflow.
- **Resistances** follow from the response times, `R = τ ρ g / A`. Elevations remain in the XML files but are not used.

The time step is 1 h (8736 steps over 52 weeks), shorter than the 4.6 h response time of the river reach.

## Regenerating the HDF5 files (optional)

```bash
unzip hfgtToolbox-v4.0.8.zip -x "__MACOSX/*" -d toolbox
cd toolbox/hfgtToolbox-2025-02-12
mkdir -p 0_Input_Data/Archive
rm -f "1_Output_Data/"*Simulation*        # the archive ships with older outputs of the same names
cp ../../0-Data/0-RawData/XMLs/Lake-Land_Simulation*.xml 0_Input_Data/
for n in 1 2 3; do echo y | python src_python/PyHFGTToolbox_Analysis.py 0_Input_Data/Lake-Land_Simulation$n.xml; done
cp 1_Output_Data/myLFES-Full-Simulation*.hdf5 ../../0-Data/1-IntermediateData/HDF5s/
```

The `echo y` answers the toolbox's prompt about running outside a Git repository.

## Using the current HFGT toolbox (v4.7.6)

The current toolbox ([LIINES/HFGTToolbox](https://github.com/LIINES/HFGTToolbox)) reads a slightly different XML format and writes JSON instead of HDF5. `0-Data/0-RawData/XMLs/toolbox-v4.7.6/` contains the three architectures in that format; they produce incidence tensors identical, entry by entry, to the HDF5 files used here. The changes from the v4.0.8 files are: the LFES name has no spaces, `inputDataFormat="defaultXML"`, `analysisMethod="default"`, `outputFileType="json"`, operands have `operandNetName` and `status`, and each process lists one operand weight per operand. The simulation scripts in this repository read the v4.0.8 HDF5 output.

```bash
cd HFGTToolbox
uv sync
cp <path-to>/HFGT-Hydrology-Model/0-Data/0-RawData/XMLs/toolbox-v4.7.6/LakeLandSimulation*.xml 2_PyHFGTInput_Data/XMLs/
uv run toolbox hfgt-analysis 2_PyHFGTInput_Data/XMLs/LakeLandSimulation1.xml 3_PyHFGT_Output_Data
```

Toolbox v4.7.6 imports `juliacall` at start-up; if it is not installed, `uv pip install juliacall` first.

### SysML v2 versions

`0-Data/0-RawData/SysMLs/toolbox-v4.7.6/` contains the three architectures in SysML v2, converted from the v4.7.6 XML files by the toolbox itself. Toolbox v4.7.6 reads them directly, and they produce incidence tensors identical, entry by entry, to those from the XML files (and so to the v4.0.8 HDF5 files used here):

```bash
cp <path-to>/HFGT-Hydrology-Model/0-Data/0-RawData/SysMLs/toolbox-v4.7.6/LakeLandSimulation*.sysml 2_PyHFGTInput_Data/SysMLs/
uv run toolbox hfgt-analysis 2_PyHFGTInput_Data/SysMLs/LakeLandSimulation1.sysml 3_PyHFGT_Output_Data
```

To convert an XML file yourself, run the conversion in Python rather than setting `outputFileType="sysml"` in the XML (in v4.7.6 that setting passes the analysed model, not the architecture, to the SysML writer, which rejects it):

```python
import copy
from hfgt_toolbox.HFGTToolbox import importInputData, exportSysMLFile
lfes = importInputData("2_PyHFGTInput_Data/XMLs/LakeLandSimulation1.xml")
exportSysMLFile(copy.deepcopy(lfes).convertLFES2SysMLDict(), "LakeLandSimulation1.sysml")
```

## Known limitation of toolbox v4.0.8

For a system with exactly two buffers, toolbox v4.0.8 builds transportation columns of the incidence matrix that add to the destination without removing from the origin. Example 1 therefore uses three buffers (Lake 1, Point 1, Point 2); systems with three or more buffers are built correctly.

## License

See `LICENSE`. The HFGT toolbox is distributed under its own license, inside `hfgtToolbox-v4.0.8.zip`.
