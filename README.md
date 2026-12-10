# Functional Group Detection

A Python script that detects selected functional groups in molecules from SDF files using atom types, bond orders and molecular connectivity.

## How this works

The script reads molecular structures from an SDF file and identifies functional groups based on the connections between atoms and their bond orders.

1. Read the SDF file and separate individual molecules.
2. Extract atom symbols, neighbouring atoms and bond orders.
3. Check each atom against predefined functional group rules.
4. Count the detected functional groups in each molecule.
5. Print the results together with the chemical name of each molecule.

## Supported Functional Groups

- Hydroxyl (-OH)
- Sulfoxide (-S=O)
- Tertiary amide (-N-C=O)
- Secondary amide (-NH-C=O)
- Primary amino group (-NH2)
- Ether (-O-)

## Requirements

Python 3, standard library only.

## Installation

```bash
git clone https://github.com/e-cerenankara/functional-group-detector.git
cd functional-group-detector
```

## Usage

```bash
python functional_group_detector.py
```

## Example

The included `sample.sdf` file contains 2-aminoethanol, a molecule with one hydroxyl group and one primary amino group.

Output:

```
******************************
2-Aminoethanol:
 -OH: 1
 -S=O: 0
 -N-C=O: 0
 -NH-C=O: 0
 -NH2: 1
 -O-: 0
```

## Limitations

- The script supports V2000 SDF files with implicit hydrogen atoms.
- Functional group detection is based on simplified connectivity rules and may not distinguish all chemical environments.
