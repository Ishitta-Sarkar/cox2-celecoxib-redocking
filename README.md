# Redocking celecoxib into COX-2 (PDB 3LN1)

A small, fully scripted redocking experiment: celecoxib is docked back into the
active site of human COX-2 using AutoDock Vina, and the top-ranked pose is
compared with the ligand position in the crystal structure. The whole workflow
runs from a single script and every number below is produced by the code in
this repository.

## Motivation

Cyclooxygenase converts arachidonic acid to prostaglandin H2, the precursor of
the prostaglandins and thromboxane. There are two isoforms. COX-1 is expressed
constitutively and supports gastric mucosal protection and platelet function.
COX-2 is induced at sites of inflammation. Non-selective NSAIDs inhibit both,
and the gastrointestinal toxicity of COX-1 inhibition is the main reason
isoform-selective inhibitors were developed.

The structural basis for selectivity is a single substitution in the active
site, Ile523 in COX-1 and Val523 in COX-2. The smaller valine opens a side
pocket that is largely inaccessible in COX-1 (Kurumbail et al., 1996).
Celecoxib, a diaryl-substituted pyrazole carrying a benzenesulfonamide group,
was designed to exploit this pocket (Penning et al., 1997), and 3LN1 is a
crystal structure of celecoxib bound in the COX-2 active site.

Redocking a ligand into the structure it was solved with is the standard first
check before docking anything else against a target. It tests whether the
chosen preparation, search box and scoring function can recover a known
binding mode. That is the purpose of this repository. It is a validation of a
protocol, not a prediction.

## Methods

**Structure.** PDB 3LN1 (X-ray, 2.40 Å) was downloaded from RCSB. Only chain A
was used. The ligand is celecoxib, residue CEL 682 of chain A.

**Receptor.** The ATOM records of chain A were extracted and converted to PDBQT
with Open Babel (hydrogens added at pH 7.4, Gasteiger charges, rigid
receptor).

**Ligand.** Celecoxib was built from its SMILES string
(`Cc1ccc(cc1)-c1cc(nn1-c1ccc(cc1)S(N)(=O)=O)C(F)(F)F`), hydrogens were added,
and a 3D conformer was generated with RDKit (ETKDG, random seed 2026) and
minimised with MMFF94. The crystal coordinates are not used as the starting
geometry. The conformer was converted to PDBQT with Meeko, which defines the
rotatable bonds and atom types. The crystallographic ligand was kept
separately as the RMSD reference, with bond orders assigned from the same
SMILES template.

**Docking.** AutoDock Vina 1.2.5 with the default Vina scoring function.

| Parameter | Value |
|---|---|
| Search box centre | geometric centre of the crystal ligand, (30.989, −22.284, −16.507) Å |
| Search box size | 22 × 22 × 22 Å |
| Exhaustiveness | 32 |
| Number of modes | 9 |
| Energy range | 20 kcal/mol |
| Random seed | 2026 |

The energy range is set high so that all nine modes are written to the output
file. With Vina's default of 3 kcal/mol the weaker modes are discarded.

**RMSD.** The heavy-atom RMSD between each docked pose and the crystal pose was
computed with RDKit (`rdMolAlign.CalcRMS`). No superposition is applied, since
both poses are already in the receptor frame, and the calculation is symmetry
aware, so equivalent atoms (the three CF3 fluorines, the two sulfonamide
oxygens, the symmetric positions of the tolyl and phenyl rings) are matched
in whichever way gives the lowest value. All 26 heavy atoms of celecoxib are
included. An RMSD of 2 Å or less is the usual criterion for a successful
redock.

## Results

| Pose | Affinity (kcal/mol) | Heavy-atom RMSD to crystal pose (Å) |
|---:|---:|---:|
| 1 | −12.263 | 0.509 |
| 2 | −10.973 | 6.167 |
| 3 | −10.505 | 6.980 |
| 4 | −9.882 | 5.687 |
| 5 | −9.015 | 6.919 |
| 6 | −8.355 | 5.020 |
| 7 | −5.863 | 14.276 |
| 8 | −5.849 | 5.261 |
| 9 | +6.749 | 14.618 |

The top-ranked pose reproduces the crystal binding mode, with a symmetry-aware
heavy-atom RMSD of 0.509 Å over 26 atoms. It is the only one of the nine poses
within 2 Å of the crystal pose; the others lie between 5.0 and 14.6 Å away. The
best Vina score is −12.263 kcal/mol. The same values are in
`results/pose_summary.csv` and `results/summary.json`.

![Vina affinity of each pose](figures/pose_affinities.png)

![Heavy-atom RMSD of each pose to the crystal ligand](figures/rmsd_summary.png)

Pose coordinates are in `results/docked_poses.pdbqt` and
`results/docked_poses.sdf`, and the full Vina output is in `results/vina.log`.

## Reproducing the results

The workflow was run on Linux (x86_64) with Python 3.13.

```
git clone <this repository>
cd cox2-celecoxib-docking-md
./run_all.sh
```

`run_all.sh` creates a virtual environment and installs `requirements.txt`,
downloads the Vina 1.2.5 Linux binary into `bin/` unless `vina` is already on
the PATH, and then runs the three stages in order:

1. `scripts/01_prepare.py` downloads 3LN1, splits protein and ligand, and
   writes the receptor, ligand and box files to `prepared/`.
2. `scripts/02_dock.sh` runs Vina with the settings above and writes
   `results/docked_poses.pdbqt` and `results/vina.log`.
3. `scripts/03_analyze.py` parses the output, computes the RMSDs, and writes
   the summary files and both figures.

The script finishes by running the unit tests. On an 8-core machine the whole
run takes under a minute. On another platform, install Vina 1.2.x yourself and
put it on the PATH. The tests alone can be run with `python -m pytest tests`;
they cover the parsing helpers and need no docking output.

Vina's search is stochastic. The seed is fixed, and a clean rerun on the
machine used here gave identical affinities and RMSDs. I have not checked
whether other seeds, CPU counts or Vina builds give the same ranking.

## Limitations

- **This is self-docking.** The receptor is in the conformation induced by
  celecoxib, so recovering the crystal pose is the easiest case. It says
  nothing about cross-docking into other COX-2 structures, about induced-fit
  effects, or about how well the protocol ranks different compounds.
- **One structure, one chain, one ligand, one seed.** A single success
  with an RMSD of 0.509 Å is not a statistical result.
- **The receptor is rigid.** No side chains were made flexible, although
  residues lining the COX-2 side pocket may move between ligand-bound
  structures.
- **Heme, waters, glycans and detergent were removed.** Heme, the N-acetyl
  glucosamine glycans and the octyl glucoside molecule present in the crystal
  were omitted, together with all crystallographic waters. Heme sits near the
  peroxidase site rather than at the cyclooxygenase site, but its removal still
  changes the receptor surface, and any water-mediated contacts of celecoxib are
  not represented.
- **Protonation was automatic.** Hydrogens and charges came from Open Babel at
  pH 7.4 and Gasteiger charges, with no residue-by-residue inspection of
  histidine tautomers or other titratable groups. Celecoxib was treated as the
  neutral molecule.
- **−12.26 kcal/mol is a Vina score, not an experimental affinity.** The
  scoring function is an empirical approximation, and its values are not
  calibrated to this system. This value is more negative than I would expect
  for celecoxib and should not be quoted as a binding free energy or compared
  with measured IC50 or Kd values. The positive score of pose 9 (+6.749
  kcal/mol) is a strained, poorly fitting pose and is reported only for
  completeness.
- **No molecular dynamics.** Despite the repository name, the work here covers
  docking only. No dynamics simulation has been run, and no pose has been
  refined or rescored.

## Repository layout

```
run_all.sh              end-to-end workflow
requirements.txt        pinned Python dependencies
scripts/                preparation, docking and analysis scripts, parsing helpers
tests/                  unit tests for the parsing helpers
results/                Vina output, pose table, summary, docked poses
figures/                the two figures shown above
```

`data/` (the downloaded PDB file), `prepared/` (receptor and ligand inputs) and
`bin/` are regenerated by `run_all.sh` and are not tracked.

## Author

Ishitta Sarkar — M.Tech in Bioinformatics (in progress, expected 2028); B.Tech Biotechnology (Honours), Dr. A.P.J. Abdul Kalam Technical University, 2022–2026

[Website](https://ishitta-sarkar.github.io) · [ORCID](https://orcid.org/0009-0008-1028-6010)

## License

MIT. See `LICENSE`.

## References

- Trott, O. and Olson, A. J. AutoDock Vina: improving the speed and accuracy of
  docking with a new scoring function, efficient optimization, and
  multithreading. *J. Comput. Chem.* 31, 455–461 (2010).
  doi:10.1002/jcc.21334
- Eberhardt, J., Santos-Martins, D., Tillack, A. F. and Forli, S. AutoDock Vina
  1.2.0: new docking methods, expanded force field, and Python bindings.
  *J. Chem. Inf. Model.* 61, 3891–3898 (2021). doi:10.1021/acs.jcim.1c00203
- Wang, J. L. et al. The novel benzopyran class of selective cyclooxygenase-2
  inhibitors. Part 2: the second clinical candidate having a shorter and
  favorable human half-life. *Bioorg. Med. Chem. Lett.* 20, 7159–7163 (2010).
  doi:10.1016/j.bmcl.2010.07.054. This is the primary citation listed by the
  PDB for entry 3LN1.
- Kurumbail, R. G. et al. Structural basis for selective inhibition of
  cyclooxygenase-2 by anti-inflammatory agents. *Nature* 384, 644–648 (1996).
  doi:10.1038/384644a0
- Penning, T. D. et al. Synthesis and biological evaluation of the
  1,5-diarylpyrazole class of cyclooxygenase-2 inhibitors: identification of
  4-[5-(4-methylphenyl)-3-(trifluoromethyl)-1H-pyrazol-1-yl]benzenesulfonamide
  (SC-58635, celecoxib). *J. Med. Chem.* 40, 1347–1365 (1997).
  doi:10.1021/jm960803q
- O'Boyle, N. M. et al. Open Babel: an open chemical toolbox. *J. Cheminform.*
  3, 33 (2011). doi:10.1186/1758-2946-3-33
- Meeko: preparation of small molecules for AutoDock (version 0.8.0), Forli
  Lab, Scripps Research. https://github.com/forlilab/Meeko
- RDKit: open-source cheminformatics. https://www.rdkit.org
