# Inspect

Tell KOSMIC how to read this dataset. Nothing downstream — QC, clustering,
differential expression, meta-analysis — can run until it knows which column
identifies a **sample**, which identifies a **condition**, and what each
condition value *means*.

One screen. On the left, the samples: one row per sample with its cell
count, condition and QC numbers, so you can see the setup produced the
groups you expected. On the right, the setup form: the columns, the
condition roles, and **Save setup** at its foot. The table shows the
study as saved, so it changes when you save.

## The setup form

### Columns

Three dropdowns — Sample, Condition, Cell type (optional) — each picking an
`obs` column, with what it holds written under it (8 unique samples; 2
values: NF, DCM).

**Sample** must identify the *donor or biological replicate*, not the
sequencing run. Pseudobulk aggregates cells within a sample and every
downstream test treats samples as the unit of replication, so getting this
wrong inflates your n and your significance with it.

**Browse all N columns…** opens the full column list: every `obs` column with
its type, how many distinct values it holds, and example values. This is one
row per *column*, unlike the samples table's one row per *sample*. Use it when
you are not sure which column holds what — the `Designate as` dropdown in its
last column does the same job as the three combos.

### Condition roles

One row per distinct value of the condition column, each assigned a role:

- **Control** — the reference group
- **Disease** — the comparison group
- **Exclude** — kept in the dataset, left out of the contrast

You need at least one Control and one Disease for a comparison. KOSMIC pre-fills a guess from the value names; check it, because the
guess is a pattern match and cannot know your study's conventions.

**Renaming a value**: double-click it. The new name replaces the old one
throughout the condition column when you press Save setup. Renaming onto
a name another row already holds is refused — merging two conditions is a
different operation and is not what this does.

**Set condition per sample…** opens a dialog for labelling each sample
individually. You need it only when the dataset arrived with no condition
column; the labels you enter there *become* the values the roles are
given to. When a condition column already exists the dropdown offers all of its
values, and changing one rewrites that column for every cell of that sample.

## Adding donor metadata from a table

Deposited objects often carry only the donor id and the arm; age, sex
and aetiology live in the paper's supplementary table. **Add donor
metadata from a table…** (under *Browse all columns…*) reads a CSV, TSV,
Excel or R `.rds` table with one row per donor, finds the column that holds the
study's sample ids, and reports the match — 38 of 38, or 34 of 38 with
the missing four named. Samples not in the table get blank values; the
import never fails on a missing id, because papers and deposits disagree
on the odd one.

Only the columns you tick are added. Sex- and age-like columns are ticked
for you, because those two feed the analysis; everything else (BMI,
ejection fraction, comorbidities) is off, because every column added is
one more entry in every metadata list. Each chosen column becomes one
value per cell under a tidied name (`Etiology of HF` → `etiology_of_hf`),
which you can edit in the dialog.

An imported sex column is offered for the **Sex** designation at once, so
after *Save setup* the samples table checks it against the inferred sex. An
imported age or aetiology column is offered as a covariate in
differential expression, and can be used to split off donors (see
*Exclude* below). The import is recorded in the study's provenance with
the table name, the key column and the columns added.

The same dialog takes a table with **one row per cell**, such as a
depositor's cell annotation with genotype, region and mouse for each
cell. When a column matches at least as many of the cell names as
another matches of the sample ids, the table is joined cell by cell, and
the dialog reports how many cells matched. A per-cell table that also
names each cell's sample (its plate, for example) is still joined cell
by cell. An R data frame saved as `.rds` can be read directly;
its row names become a column called `row_names`. To pool several
libraries from one animal (two sorted fractions of one mouse, for
example), add a column that names the animal and designate it as
**Sample** under Dataset Mapping, so pseudobulk sums the libraries.

## What Exclude actually does

The cells stay in the dataset. They are simply never part of a comparison.

```
Inspect        obs['_role'] = disease | control | exclude
   ↓
Pseudobulk     one row per sample, carrying its role
   ↓
DE             disease_mask = role == 'disease'
               control_mask = role == 'control'
               excluded samples are in neither
   ↓
Meta-analysis  reads per-study DE results, so exclusions are already applied
```

Use it for an arm that is not part of your question — a HCM cohort in a study
you are mining for DCM, or a treatment group you are not comparing.

Two things worth knowing:

- Exclude works on a **condition value**, not a sample. To drop one donor,
  or a few, give them their own value first: open **Set condition per
  sample…**, type a new label into those samples' condition box (for
  example `DCM_paediatric`), Apply, and the new value appears in Condition
  Roles, where you set it to Exclude. The original column is untouched, so
  a sensitivity run is one role change back to Disease or Control.
- Excluded samples still influence the **gene filter** — the prevalence
  test that decides which genes are worth testing runs over the whole
  pseudobulk matrix. They never affect a fold change or a p-value, but they
  can affect which genes get tested at all.

## The samples table

One row per sample: cell count, condition, median genes detected per cell,
mitochondrial percentage, doublet rate once Scrublet has run, and the
sample's sex.

**Sex** is read from the data, not the metadata: XIST is expressed in every
female cell and no male cell, and the Y-chromosome genes (DDX3Y, UTY,
KDM5D, RPS4Y1, EIF1AY, USP9Y) the reverse, so summed over a sample's cells
the two signals separate completely. Saving the setup writes the call to
`obs['sex_inferred']`, one value per cell, so it is available as a
covariate in differential expression and for the methods text. If the
file has a sex column, designate it as **Sex** in the column mapping (the
usual names are picked up automatically); the study then keeps that
column, and the **Sex check** column reports any sample whose call
disagrees with it — a mislabelled or swapped sample. With no recorded
sex, the inferred column becomes the study's sex column.

Two other things the check can show. **Mixed signal**: a sample carrying
both XIST and Y-gene counts well above zero, which means cells of both
sexes are in it — ambient contamination, or a multiplexed library that
was not demultiplexed. The call is still made (from the larger signal),
but the sample deserves a look. **No signal**: neither gene set is
detected, usually because the matrix does not contain them. Hover the
cell for the counts per million behind the flag.

This is the verification step. Look for a sample with far fewer cells than the
rest, an outlying mitochondrial fraction, or — most importantly — a sample in
the wrong group.

Once roles are set the condition column shows `control` / `disease` /
`exclude` rather than the original values, because that is what the analysis
will actually use. It is the fastest way to confirm an exclusion landed where
you meant it.

## A study with nothing to compare

A dataset with one condition (a healthy atlas, one tissue) has no
condition column to set. Choose the sample column and save: the step is
done, with no comparison. QC, Cluster, Marker Check and Decontaminate work without one; Differential Expression needs two groups.

## Removing cells

**Remove cells…** (in the setup form) opens a dialog that deletes cells
you do not want before anything is computed on them — for example keeping
only the authors' endothelial cells. Untick a value of a column and its
cells are deleted and the file rewritten; getting them back means
re-importing the study.

## Why roles rather than labels

Studies name the same thing differently — `NF`, `Donor`, `Healthy`, `control`
all mean the reference group. Roles normalise that once, here, so DE and
meta-analysis compare like with like across studies without pattern-matching
condition strings at every step.

It also makes the third state explicit. A study with three arms has a group
that belongs to neither side of your contrast, and `exclude` says so, rather
than leaving it to be silently dropped or silently included.

## When you are done

**Save setup** writes `obs['_role']`, `uns['role_map']` and the standardised
`sample` / `condition` / `cell_type` columns to the h5ad, records the step in
the study's provenance, and refreshes the samples table.

Nothing is written until you press it, so a mapping or rename you think better
of is abandoned by leaving the page.
