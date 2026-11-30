# Bundled Core Monomer Library

This directory contains a minimal subset of 32 standard polymer and solvent
monomer restraint dictionaries (the 20 standard L-amino acids, `MSE`, `ACE`,
`NME`, standard DNA/RNA nucleotides `DA/DC/DG/DT/A/C/G/U`, and `HOH`) so MIFit
can bond modern PDB v3/mmCIF hydrogens and apply Refmac5/AceDRG bond and angle
restraints out of the box without requiring CCP4 to be installed or sourced.

## Source & License

* **Source:** CCP4 Monomer Library (Refmac5 / AceDRG dictionary), extracted from CCP4 9.0 (`$CLIBD_MON`).
* **Upstream:** https://github.com/MonomerLibrary/monomers
* **License:** GNU Lesser General Public License v3.0 (LGPL-3.0).

When `$CLIBD_MON` or `$CCP4` is available in the environment (or configured in
MIFit preferences), MIFit searches the full CCP4 Monomer Library first and
falls back to this bundled directory.
