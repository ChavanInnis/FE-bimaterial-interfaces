# Patterned Interface Fracture Simulation — README

To use this coe please cite:
C. van Innis, J. Teuwen, S. Teixeira de Freitas, "Failure mechanisms along patterned bimaterial interfaces", Theor. Appl. Fract. Mech.

## Overview

This toolbox simulates the failure mechanism of adhesive joints with **patterned groove/plateau interfaces** using two complementary fracture mechanics models:

- **SSY (Small-Scale Yielding)** — applies a prescribed Williams near-tip displacement field on a semi-circular far-field boundary to study local crack propagation at the interface.
- **DCB (Double Cantilever Beam)** — models the full DCB specimen geometry and applies a crack-mouth opening force to simulate global delamination.

Both models use **cohesive zone elements** to capture crack initiation and propagation along the interface and inside the groove filler material.

---

## File Structure

| File | Role |
|---|---|
| `main.py` | Entry point — collects user inputs, orchestrates meshing, .inp creation, and job submission |
| `createMeshSSY.py` | GMSH mesh generator for the SSY model |
| `createMeshDCB.py` | GMSH mesh generator for the DCB model |
| `FromMeshToInp_SSY_global.py` | Abaqus CAE script — converts the SSY mesh to a complete .inp file |
| `FromMeshToInp_DCB.py` | Abaqus CAE script — converts the DCB mesh to a complete .inp file |

---

## Prerequisites

### Python packages
- **gmsh** — Python API for mesh generation
  ```
  pip install gmsh
  ```
- **numpy**
- **scipy**

### Software
- **Abaqus** (with CAE) — required to run the `FromMeshToInp_*.py` scripts and launch simulations
  - The DCB model additionally requires an **Academic license** (for user elements U1/U2)
- Python 3.x

---

## How to Run

Launch `main.py` from a terminal:

```bash
python main.py
```

You will be prompted to select a model type and enter all parameters interactively.

### Step-by-step workflow

**STEP 1 — Parameter input**
The script asks for material properties, groove geometry, cohesive zone properties, and a job identification number.

**STEP 2 — Mesh generation (automatic)**
`createMeshSSY.py` or `createMeshDCB.py` is called to generate a structured 2D mesh using GMSH and writes `actualINPUT<jobnummer>.inp`.

**STEP 3 — Abaqus .inp creation (automatic)**
The mesh file is copied to `actualINPUT.inp` and parameters are written to `PropertiesModel.txt`. Abaqus CAE is then launched in no-GUI mode to run the appropriate `FromMeshToInp_*.py` script, which produces the final named `.inp` file.

**STEP 4 — Job submission (automatic)**
The Abaqus job is submitted interactively. Once complete, the `.odb` results file can be opened in Abaqus Viewer.

---

## Input Parameters

### Common to both models

| Parameter | Unit | Description |
|---|---|---|
| E (upper part / top adherend) | GPa | Young's modulus of the material filling the grooves |
| ν (upper part) | — | Poisson's ratio of the upper material |
| E (lower part / bottom adherend) | GPa | Young's modulus of the grooved substrate |
| ν (lower part) | — | Poisson's ratio of the lower material |
| D | mm | Groove depth |
| L | mm | Groove length (width) |
| S | mm | Groove spacing (plateau width) |
| G_int | J/m² | Fracture energy of the interface cohesive zone |
| σ_c,int | MPa | Cohesive strength of the interface |
| G_mat | J/m² | Fracture energy of the groove-filling material |
| σ_c,mat | MPa | Cohesive strength of the groove-filling material |
| Job number | — | Integer identifier appended to all output file names |

### DCB-only additional parameters

| Parameter | Unit | Description |
|---|---|---|
| h_bot | mm | Thickness of the bottom (grooved) adherend |
| E_layer | GPa | Young's modulus of the polymer interlayer |
| ν_layer | — | Poisson's ratio of the polymer interlayer |
| h_layer | mm | Thickness of the polymer interlayer |

> **Note:** The top adherend thickness is computed automatically from `h_top = h_bot * (E_bot/E_top)^0.5` to satisfy beam-stiffness matching for a symmetric DCB.

---

## Output Files

| File | Description |
|---|---|
| `PropertiesModel.txt` | Intermediate parameter file read by the Abaqus CAE scripts |
| `actualINPUT<N>.inp` | Raw GMSH mesh (temporary, deleted after processing) |
| `actualINPUT.inp` | Temporary copy of the mesh file for Abaqus (deleted after processing) |
| `SSY_<params>.inp` | Final Abaqus input file for the SSY simulation |
| `DCB_<params>.inp` | Final Abaqus input file for the DCB simulation |
| `<modelName>.odb` | Abaqus results file (generated after the job runs) |

The output file names encode all key parameters, for example:
```
SSY_Etop-10_Ebot_70_D_50_L_200_S_300_Grat_200_scrat_150.inp
```

---

## Geometry Description

### SSY model
- Structured adhesive layer with periodic groove/plateau features centred on the crack tip
- Two concentric semi-circular boundaries: inner radius ≈ 7.5*(S+W), outer radius = 1000*max(D, S+W)
- SSY boundary conditions applied as prescribed Williams near-tip displacements on the outer circle
- For bimaterial joints (E_top ≠ E_bot) the bimaterial oscillatory field is used; for homogeneous joints the standard mode I field is used

### DCB model
- Pre-crack region from x=0 to x=55 mm
- Patterned zone from x=55 to x=100 mm
- Seven horizontal layers: bottom adherend, bottom cohesive strip, adhesive, top cohesive strip, polymer interlayer, top adherend
- Loading applied via Abaqus user elements (U1/U2) connected to a control node at the crack mouth
- Right end of both adherends is fully clamped

---

## Mesh Details

- Structured transfinite quadrilateral mesh throughout
- Element sizes are graded using a geometric progression solver (`equations()`) to transition smoothly from fine cohesive elements to coarse far-field elements
- Cohesive zone element size is derived from the Irwin characteristic length: `l_c = E*Gc/σ_c²`
- A maximum aspect ratio of 3 is enforced between horizontal and vertical cohesive element sizes

---

## Physical Groups (Abaqus Sets)

| Name | Type | Description |
|---|---|---|
| ALL | Surface | All elements |
| BOTTOMADHEREND | Surface | Bottom adherend elements |
| TOPADHEREND | Surface | Top adherend elements |
| COHESIVEHOR | Surface | Horizontal cohesive zone elements |
| COHESIVEVER | Surface | Vertical cohesive zone elements (groove edges) |
| POLYMER | Surface | Groove filler elements |
| INTERLAYER | Surface | Interlayer elements (DCB only) |
| BOTTOMCIRCLE | Line | Bottom arc boundary nodes (SSY only) |
| TOPCIRCLE | Line | Top arc boundary nodes (SSY only) |
| ENDBEAM | Line | Right-end clamped boundary (DCB only) |

---

## Notes and Limitations

- All length units are **mm**, stress units are **MPa**, energy units are **mJ/mm²** (= kJ/m²)
- Poisson's ratio is assumed to be **0.3** in the Williams displacement field calculations (hardcoded)
- The DCB user-element approach requires an **Abaqus Academic license**
- The `FromMeshToInp_*.py` scripts must be run **inside Abaqus CAE** (they use the `mdb` object); `main.py` handles this automatically via `abaqus cae noGUI=...`
- GMSH must be installed and accessible from the Python environment used to run `main.py`. The SDK can be downloaded from here https://gmsh.info/ or using 
  pip install --upgrade gmsh
- In case of hourglass issues (see hourglassIssue.png), change the element type in the function elemConnectiv() in the 'FromMeshToInp_*.py' from CPE4R to CPE4

## Modiying bounary conditions and incrementation
- To be done in the FromMeshToINP_*.py files
