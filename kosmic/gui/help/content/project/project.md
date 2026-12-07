# Project folder

A project is a folder. Everything KOSMIC produces for an analysis lives
under it, one subfolder per study, so the folder is the whole record —
copy it and you have copied the project.

## Open, create, switch

The project menu is **Current project**, the control with the open
project's name and a down arrow at the top left of the window, after
Home. It reads *No project selected* when none is open. It has:

- **Open project…** — pick an existing project folder.
- **New project…** — opens the New project wizard (below).
- **Recent** — one click reopens one of the last five projects you
  used (folders that no longer exist are left out). The same list is on
  Home.

The Project overview's **…** menu, next to **Add study**, also has
**New project…** and **Open another project…**.

**Home** (the first tab in the top bar, the KOSMIC logo, or *All
projects…* in the project menu) has the same: **New project…**, **Open project…**, and your recent
projects with the folders they are in.

KOSMIC opens on Home and reopens the last project with it, marked
*Open now* in the recent projects. Use the project menu or Home to switch
projects.

## The New project wizard

*New project…* (on Home or in the project menu) walks
through setting a project up, one page at a time:

1. **Create project** — a name and the folder it goes in. KOSMIC makes
   the folder and a `meta_analysis/` subfolder inside it.
2. **Add studies** — the accession of each dataset (for example
   `GSE183852`; several at once, separated by commas). Each becomes a
   study folder. A meta-analysis needs at least two.
3. **Import data** — each study's dataset: a local h5ad, Seurat RDS or
   CSV file, a GEO download, or assembled from parts; see
   [Import data](data.md). Local files are converted in the background,
   one at a time, and each study shows its state (*Waiting*,
   *Converting*, *Has data*). You can leave any study for later.
4. **Review** — what was made. *Finish* opens the project; conversions
   still running carry on, and the Project overview's Status column shows
   them arriving.

Studies and data can also be added later, from the Project overview (*Add
study*, and a study's *Add data*).

## What is safe to touch

The folder is yours. Things that are fine to do in a file manager:

- Copy or move the whole project. Paths inside it are relative.
- Delete a study folder you no longer want (or use *Remove study…* in
  the study's menu, which does the same thing).
- Look at anything in `results/` — the CSVs and figures are meant to be
  opened.

Things to avoid:

- **Renaming a study folder.** The folder name is the study's accession,
  and the files inside are named after it.
- **Editing files in `processed_data/`.** The working h5ad and its
  `provenance.json` record every setting used to make it; the Methods
  pages read that record.
- **Putting your own folders at the top level.** A top-level folder
  that contains a `raw_data/`, `processed_data/` or `results/`
  subfolder is treated as a study. Plain folders of notes are
  ignored, but a copy of a study is not.

## On a shared drive

A project on a network drive works, but the h5ad files are large and
every workspace reads them in full. Copy the project locally for
analysis and back to the share when you are done.
