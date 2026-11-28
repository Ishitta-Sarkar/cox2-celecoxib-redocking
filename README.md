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

**Second target.** For COX-1 I used PDB 1EQG, the ovine (sheep) COX-1 structure
with ibuprofen bound (X-ray, 2.61 Å). There is no human COX-1 crystal structure
of comparable quality, so an ovine structure is the standard choice; ovine COX-1
shares roughly 90% sequence identity with human COX-1, and the active-site
residues are conserved, but it is not the human enzyme and the absolute scores
should be read with that caveat. COX-2 is the same 3LN1 chain A used in the
redocking above.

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
| diclofenac | −8.315 | −8.445 | +0.130 | COX-2 preferential |
| aspirin | −6.397 | −6.333 | −0.064 | COX-1 selective (covalent) |
| naproxen | −8.766 | −8.221 | −0.545 | COX-1 preferential |

The table is sorted by the docking selectivity index, from most to least
COX-2-selective as predicted. The same numbers are in
`selectivity/results/selectivity_summary.csv`.

![COX-1 and COX-2 docking scores for the panel](selectivity/figures/cox1_cox2_scores.png)

![Selectivity index per ligand](selectivity/figures/selectivity_index.png)

### Comparison with experiment

The experimental classes above follow the human whole-blood ranking of Warner
et al. (1999), the standard reference for relative COX-1/COX-2 selectivity. I
compare the ordering and the grouping, not absolute numbers, because measured
selectivity ratios vary by one to two orders of magnitude between assays and are
not on the same scale as a docking score.

**The result is a partial success.** The one effect that matters clinically —
the separation of the coxibs from the traditional NSAIDs — is reproduced
cleanly. Celecoxib and rofecoxib have the two largest positive indices (+5.9 and
+3.2 kcal/mol), and both sit well above every non-selective compound, none of
which exceeds +0.3. In other words, the docking correctly places both coxibs on
the COX-2-selective side by a wide margin and leaves the traditional NSAIDs
clustered around zero.

**The finer ordering is not reproduced.** Within the non-selective group the
scores are too close together to rank meaningfully, and where they do differ
they disagree with experiment. Diclofenac, which is experimentally
COX-2-preferential, comes out essentially neutral (+0.13) rather than clearly
COX-2-leaning. Aspirin comes out neutral (−0.06), but aspirin is an irreversible,
covalent COX-1 inhibitor and its selectivity arises from a mechanism that
non-covalent docking cannot represent at all, so this value is not meaningful.
Naproxen is the only traditional NSAID the docking places on the COX-1 side
(−0.55), which happens to match its mild COX-1 preference. Within the two
coxibs, the docking makes celecoxib more selective than rofecoxib; experimental
rankings put the two close together and some assays rank rofecoxib the more
selective of the pair, so this detail should not be over-read.

So Vina scores reproduce the coarse, qualitative distinction between coxibs and
traditional NSAIDs on this pair of structures, but they do not reliably rank
selectivity within the non-selective series, and they cannot capture aspirin's
covalent mechanism. This is the expected behaviour and is reported as it came
out, with no tuning to improve the agreement.

### Limitations specific to this comparison

- **Cross-target scoring is the weakest use of a docking score.** Vina's scoring
  function is an empirical approximation fitted to reproduce binding geometries
  and, loosely, affinities; it is known to be poor at ranking affinities across
  different chemical series and poorer still at comparing scores between two
  different receptors. The selectivity index subtracts two such scores, so it
  inherits the error of both. The coarse coxib/non-coxib separation survives
  this; the fine ranking does not, which is consistent with the method's known
  limits.
- **Different structures, different species.** COX-2 is human (3LN1) and COX-1 is
  ovine (1EQG), solved at different resolution and in complex with different
  ligands, so the two receptors are not matched controls. A cleaner design would
  dock into matched structures of both human isoforms.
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
