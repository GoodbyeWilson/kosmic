# Label agreement

How the nuclei of each label in one obs column are labelled in a second
column. The usual comparison is a study's own cell types (`cell_type`,
from annotating the study on its own) against the labels the atlas gave
the same nuclei (`cell_type_atlas`). The authors' labels
(`cell_type_author`) can be compared in the same way.

Each row is a label of the first column. Each cell is the percentage of
that row's nuclei that carry the column's label in the second column, so
each row sums to 100. Labels found in both columns lie on the diagonal,
and the title gives the share of all nuclei that have the same label in
both columns.

## Controls

| Control | Effect |
|---|---|
| **Labels** | The first label column (the rows). |
| **Compared with** | The second label column (the columns). It must differ from the first. |
| **Studies** | *This study* compares the two columns in the study's dataset. *Every study in the project* reads the two columns from each study's file and pools their nuclei; the figure and the summary then cover all of them. The page starts on *Every study in the project* when the atlas is open, and on *This study* otherwise. |
| **Percentages in the cells** | Writes each cell's percentage (cells under 0.5% are left blank). |

Two labels count as the same only when their names are identical; no
mapping between different vocabularies is made. Nuclei without a label
in either column, and nuclei whose role is *exclude*, are left out.
Labels such as Unknown are kept, so a nucleus that is Unknown in one
column and typed in the other counts as a disagreement.

To compare the atlas with the annotation of each study, open the atlas
and keep *Every study in the project* with `cell_type` and
`cell_type_atlas`: in each study, `cell_type_atlas` holds the labels the
atlas gave that study's nuclei. If the studies already held atlas
labels when the atlas was combined, the atlas file has its own
`cell_type_atlas` column, carried in from the studies; it holds the
labels of that earlier atlas, so comparing the atlas file's two columns
with *This study* does not measure this.

The share for all studies is pooled: it is the nuclei with the same label
in every study divided by all the nuclei compared, so each nucleus counts
once and a study with more nuclei counts for more. It is not the mean of
the studies' percentages.

*Every study in the project* skips the atlas folder (`_master`), which
holds the combined nuclei rather than a study, and skips any study whose
file lacks one of the two columns. The skipped studies are listed in the
summary file.

Exporting also writes two CSV files beside the figure: the number of
nuclei for each pair of labels (`<name>.csv`), and for each study and
for all studies together the number of nuclei compared, the number with
the same label and that share in percent (`<name>_summary.csv`).
