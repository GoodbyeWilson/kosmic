# Study agreement

Do the studies agree with each other, gene by gene? This step reads each
study's own DE results, so it needs no pooling run; it can be run as soon
as studies are chosen on Load Data, and needs at least two.

Each study's significant genes are looked for in the other studies, in
the same direction. A gene a study did not measure does not count against
it: agreement is counted only over the genes the other study tested.

## The screen

The views on the left; on the right the studies chosen and what the check
does, with **Run study agreement** at the panel's foot. Run is the
screen's one blue button until the check has run; then *Continue* is.

## Views

| View | Shows |
|---|---|
| **Study by study** | A grid: each row is one study's significant genes, each column a study they are checked in. A cell is the % of the row study's genes also found, in the same direction, in the column study. A row and its column can differ. Given twice: found = significant (FDR < 0.05) in the same direction, and found = changed in the same direction (no p-value). |
| **Each study's genes** | One row per study: how many of its significant genes are found again in the others. *Orphans*: found in no other study. *Half or more*: found in at least half of all the studies. |
| **Each gene** | One row per gene measured in any study: in how many studies it is significant in its usual direction. A gene up in 4 studies and down in 1 counts 4. |

The last two give each count three ways: **(S)** FDR < 0.05, **(L)**
p < 0.05, **(D)** same direction only; always the same direction.

A study whose genes are rarely found elsewhere is the odd one out; many
orphans across every study mean the studies disagree, and a pooled result
should be read with that in mind.

## What is recorded

Each run is recorded in the selection's methods record: the studies, the
number of genes significant in at least one, and the mean share of a
study's significant genes found in no other study.
