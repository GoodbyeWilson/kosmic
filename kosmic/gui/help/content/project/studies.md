# Add studies

A study is one published dataset. Adding one creates its folder; the
data comes next.

## Adding studies

**Add study**, in the Studies step, asks for accession IDs — paste several at once, one per
line or separated by commas. Each becomes a folder with the standard
layout (`raw_data/`, `processed_data/`, `results/`) and appears as a
row in the table with nothing ticked.

Name studies by their public accession where one exists (`GSE183852`,
`SCP1303`). The name is used for the folder, for every file inside it,
and as the study label in every figure and table downstream, including
the meta-analysis forest plots — so it should be something a reader of
your paper can look up.

Adding a study fetches nothing. It is a promise that data will follow.

## Two is the floor

A meta-analysis pools studies, so the step is ticked at two. In
practice more is better: with two studies the random-effects model
cannot estimate heterogeneity well, and every pooling method behaves
the same. Five or more is where the method choice starts to matter.

## Removing a study

**Remove selected study…** in the Studies step (or *More › Remove study*
in the study card) deletes the selected study's folder and
everything in it — data, results, figures. A confirmation is requested first; there is no undo. If
you might want it back, move the folder out of the project instead.

## The count

Beside the table's title the page says how many independent studies
the project holds: `5 independent studies`. Only studies count towards
the floor. Subsets and the atlas are made later, in scRNA and by Create
atlas, and do not need adding.
