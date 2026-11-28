# Redocking celecoxib into COX-2 (PDB 3LN1)

A small, fully scripted redocking experiment: celecoxib is docked back into the
active site of murine (mouse) COX-2 using AutoDock Vina, and the top-ranked
pose is compared with the ligand position in the crystal structure. The whole
workflow runs from a single script and every number below is produced by the
code in this repository.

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
was used. The ligand is celecoxib, residue CEL 682 of chain A. The protein in
3LN1 is murine COX-2 (*Mus musculus*, UniProt Q05769), not the human enzyme; its
sequence is 86.8% identical to human COX-2 (UniProt P35354). The results below
are for the murine protein and are not assumed to transfer to human COX-2.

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

## Selectivity: do Vina scores reproduce COX-2 selectivity?

### Question

Celecoxib and rofecoxib were designed to inhibit COX-2 over COX-1, while
ibuprofen, naproxen and diclofenac are traditional NSAIDs that act on both
isoforms, and aspirin is a covalent COX-1-leaning inhibitor. A natural test of a
docking protocol is whether its scores recover this known ordering. If docking
scores a compound more favourably at COX-2 than at COX-1, that is the direction
expected for a coxib. Here I dock a six-compound panel into both isoforms and
ask whether the scores separate the coxibs from the rest.

### Method

**Second target.** The COX-1 reference here is a single structure, and the
choice matters (see the section on the COX-1 reference structure below). I used
PDB 1EQG, the ovine (sheep) COX-1 structure
with ibuprofen bound (X-ray, 2.61 Å). There is no human COX-1 crystal structure
of comparable quality, so an ovine structure is the standard choice; ovine COX-1
shares roughly 90% sequence identity with human COX-1, and the active-site
residues are conserved, but it is not the human enzyme and the absolute scores
should be read with that caveat. COX-2 is the same murine 3LN1 chain A used in
the redocking above, so neither receptor is human.

**Panel.** celecoxib and rofecoxib (COX-2 selective), ibuprofen, naproxen and
diclofenac (traditional NSAIDs), and aspirin. Each was built from its SMILES
string, embedded and minimised with RDKit, and prepared with Meeko, exactly as
in the redocking stage.

**Docking.** Identical settings for both targets: a 22 Å cubic box centred on
each structure's own crystallographic ligand (celecoxib for COX-2, ibuprofen
for COX-1), exhaustiveness 32, energy range 20, seed 2026, rigid receptor
prepared with Open Babel. For each ligand at each target I take the best (most
negative) Vina score across the nine poses.

**Selectivity index.** I define the index as the COX-1 score minus the COX-2
score. Because Vina scores are negative, a compound that scores more favourably
at COX-2 gives a positive index, which is the direction expected for a
COX-2-selective drug.

### Results

| Ligand | COX-1 best (kcal/mol) | COX-2 best (kcal/mol) | Selectivity index (COX-1 − COX-2) | Experimental class |
|---|---:|---:|---:|---|
| celecoxib | −6.364 | −12.263 | +5.899 | COX-2 selective |
| rofecoxib | −7.594 | −10.770 | +3.176 | COX-2 selective |
| ibuprofen | −7.448 | −7.739 | +0.291 | non-selective / COX-1-leaning |
| diclofenac | −8.315 | −8.445 | +0.130 | poor selectivity (IC50 ratio ≈ 0.5) |
| aspirin | −6.397 | −6.333 | −0.064 | COX-1 selective (covalent) |
| naproxen | −8.766 | −8.221 | −0.545 | COX-1 preferential |

All values in the table use 1EQG as the COX-1 structure. The table is sorted by
the docking selectivity index, from most to least COX-2-selective as predicted.
The same numbers are in
`selectivity/results/selectivity_summary.csv`.

![COX-1 and COX-2 docking scores for the panel](selectivity/figures/cox1_cox2_scores.png)

![Selectivity index per ligand](selectivity/figures/selectivity_index.png)

### Dependence on the COX-1 reference structure

Using 1EQG alone as the COX-1 reference overstates celecoxib's apparent COX-2
preference. 1EQG is solved with ibuprofen, not celecoxib. The follow-up study
([cox-selectivity-crossdocking](https://github.com/Ishitta-Sarkar/cox-selectivity-crossdocking)) docked celecoxib into five ovine COX-1
structures. Against the COX-2 score of −12.263 kcal/mol the index (COX-1 score
minus COX-2 score, as defined above) is:

| COX-1 structure | Bound ligand | Celecoxib score (kcal/mol) | Index (COX-1 − COX-2) |
|---|---|---:|---:|
| 1EQG | ibuprofen | −6.364 | +5.90 |
| 3KK6 | celecoxib | −10.658 | +1.61 |
| 3N8Y | diclofenac | −5.335 | +6.93 |
| 1EQH | flurbiprofen | −6.574 | +5.69 |
| 4O1Z | meloxicam | −7.638 | +4.63 |

The better-matched reference is 3KK6, the COX-1 structure solved with celecoxib
itself. With it the index is +1.61 kcal/mol, not the +5.90 obtained with 1EQG
(in the sign convention of the cross-docking repository, which subtracts COX-1
from COX-2, these are −1.61 and −5.90). Across the five COX-1 structures the
index ranges from +1.61 to +6.93 kcal/mol, so the choice of a single COX-1
structure changes the apparent selectivity by more than 5 kcal/mol. A
difference between two docking scores against two single structures is
therefore not a reliable measure of selectivity. The full analysis, with nine
ligands, five COX-1 and nine COX-2 structures and three random seeds, is in the
cross-docking repository. Averaged over all structures it finds a weak,
non-significant correlation between docking-score differences and the measured
whole-blood selectivity ratios (Spearman ρ = 0.23, p = 0.55, n = 9).

The values for the other ligands in the table above differ by up to about
0.23 kcal/mol from the corresponding entries of the cross-docking repository
(aspirin is not in that panel). I did not trace the source of these small
differences; the celecoxib values are identical in both.

### Comparison with experiment

The experimental classes above follow the human whole-blood ranking of Warner
et al. (1999), the standard reference for relative COX-1/COX-2 selectivity. I
compare the ordering and the grouping, not absolute numbers, because measured
selectivity ratios vary by one to two orders of magnitude between assays and are
not on the same scale as a docking score.

**On this single pair of structures the coxibs separate from the rest, but the
result is not robust.** With 1EQG as the COX-1 reference, celecoxib and
rofecoxib have the two largest positive indices (+5.9 and +3.2 kcal/mol), and
every non-selective compound has an index of +0.3 or below. That is what this one
pair of structures gives. As shown above, the celecoxib figure falls to +1.6
kcal/mol with the better-matched COX-1 structure 3KK6, and in the cross-docking
study the 3LN1 − 1EQG difference used here correlates only weakly with the
Warner et al. ratios (Spearman ρ = 0.43, p = 0.24, n = 9). The separation seen
in the table should not be read as evidence that the protocol measures
selectivity.

**The finer ordering is not reproduced.** Within the non-selective group the
scores are too close together to rank meaningfully. Diclofenac comes out
essentially neutral (+0.13), which is consistent with its poor selectivity in
the whole-blood assay (COX-2/COX-1 IC50 ratio about 0.5; Warner et al., 1999).
Aspirin also comes out neutral (−0.06), but aspirin is an irreversible,
covalent COX-1 inhibitor and its selectivity arises from a mechanism that
non-covalent docking cannot represent at all, so this value is not meaningful.
Naproxen is the only traditional NSAID the docking places on the COX-1 side
(−0.55), which happens to match its mild COX-1 preference. Within the two
coxibs, the docking makes celecoxib more selective than rofecoxib; experimental
rankings put the two close together and some assays rank rofecoxib the more
selective of the pair, so this detail should not be over-read.

So on this pair of structures Vina scores separate the coxibs from the
traditional NSAIDs, but that separation depends on the choice of COX-1
structure, the scores do not rank selectivity within the non-selective series,
and they cannot capture aspirin's covalent mechanism. This is reported as it came
out, with no tuning to improve the agreement.

### Limitations specific to this comparison

- **Cross-target scoring is the weakest use of a docking score.** Vina's scoring
  function is an empirical approximation fitted to reproduce binding geometries
  and, loosely, affinities; it is known to be poor at ranking affinities across
  different chemical series and poorer still at comparing scores between two
  different receptors. The selectivity index subtracts two such scores, so it
  inherits the error of both. The apparent coxib/non-coxib separation holds
  only for the pair of structures used here and is not robust to the choice of
  COX-1 structure (see above); the fine ranking does not hold at all, which is
  consistent with the method's known limits.
- **One COX-1 structure.** Everything in the selectivity table rests on a single
  COX-1 structure (1EQG). Against the better-matched 3KK6 the celecoxib index
  falls from +5.90 to +1.61 kcal/mol, and across five COX-1 structures it spans
  +1.61 to +6.93. Single-structure score differences are not a reliable
  selectivity measure; see the section on the COX-1 reference structure and the
  [cross-docking study](https://github.com/Ishitta-Sarkar/cox-selectivity-crossdocking).
- **Different structures, different species.** COX-2 is murine (3LN1) and COX-1 is
  ovine (1EQG), solved at different resolution and in complex with different
  ligands, so the two receptors are not matched controls and neither is human. A
  cleaner design would use several structures of each isoform, as the
  cross-docking study does.
- **The receptors are rigid and stripped**, exactly as in the redocking stage:
  heme, glycans, detergent and waters removed, automatic protonation. The COX-2
  selectivity pocket in particular depends on side-chain positions that a rigid
  receptor cannot adjust.
- **One seed, one pose each.** Only the single best pose per ligand is used, and
  the search is stochastic.
- **Aspirin cannot be modelled here at all**, since it acetylates Ser530
  covalently; its docking score reflects only weak non-covalent binding and
  should be disregarded for selectivity.

## Repository layout

```
run_all.sh              end-to-end workflow (redocking, then selectivity)
requirements.txt        pinned Python dependencies
scripts/                preparation, docking, analysis and helper modules
tests/                  unit tests for the parsing and selectivity helpers
results/                redocking Vina output, pose table, summary, docked poses
figures/                the two redocking figures
selectivity/results/    panel scores, selectivity table and findings
selectivity/figures/    the two selectivity figures
```

`data/` (downloaded PDB files), `prepared/`, `selectivity/prepared/` and `bin/`
are regenerated by `run_all.sh` and are not tracked.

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
- Warner, T. D. et al. Nonsteroid drug selectivities for cyclo-oxygenase-1
  rather than cyclo-oxygenase-2 are associated with human gastrointestinal
  toxicity: a full in vitro analysis. *Proc. Natl. Acad. Sci. USA* 96,
  7563–7568 (1999). doi:10.1073/pnas.96.13.7563
- O'Boyle, N. M. et al. Open Babel: an open chemical toolbox. *J. Cheminform.*
  3, 33 (2011). doi:10.1186/1758-2946-3-33
- Meeko: preparation of small molecules for AutoDock (version 0.8.0), Forli
  Lab, Scripps Research. https://github.com/forlilab/Meeko
- RDKit: open-source cheminformatics. https://www.rdkit.org
