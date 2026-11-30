# ADR-020: One page framework for the KOSMIC interface

- Status: Proposed (2026-11-30). For review before any page is migrated.
- Scope: the desktop GUI only. No analysis code changes.

## Problem

Each workflow step organises its page differently. A design review of five
scRNA screens (Load Data, Gene Names, Inspect, Quality Control, Cluster)
found no fixed place for: the page title and explanation, the active
dataset, the primary action, the analysis settings, the completion status,
and the way on to the next step. Load Data has a "Continue to Gene Names"
button; later pages rely on the sidebar.

An audit of the code (2026-11-30) shows this holds across all workspaces:

- **Titles.** Five different mechanisms: role `page_header` (16 px), role
  `header` (15 px), a hard-coded `QFont("Segoe UI", 14)` bold label, a font
  +4, and role `section_title`, which has no theme rule. The analysis pages
  (QC, Cluster, Gene DE, Pathway DE, Enrichment, Gene MA, Validation,
  Comparison, Subset) have no page title, only an upper-case section header
  in the sidebar. Meta Methods has none at all.
- **Primary action.** In five places: pinned under the settings (Gene DE,
  Gene MA), inside each settings card (QC, Cluster; QC uses a plain
  `QPushButton`), in the middle of the sidebar (Gene Names, Comparison),
  inline in the body (Decontaminate), top-right of a tab (Inspect).
- **Next step.** "Continue to X" is a copied block on the two Load Data
  pages (bottom right) and a centred "Continue" on Meta Select Studies.
  No other page has one.
- **Completion.** Only QC and Cluster tick their cards. DE and Meta cards
  never call `set_completed`. Other pages use a chip, a banner, the Run
  button turning into "Re-run", or a free-text label.
- **Tables.** scRNA and Project tables have alternating rows off; DE, Meta
  and Annotate have them on; Comparison uses a plain table. Sidebar widths
  are 320, 300/260 (Project) and 220 (Figures).
- **Styling.** 71 `role` names in one stylesheet, about 15 of them unused
  and two used in code but missing from it. The only design token is the
  font-size ladder; spacing, radii and margins are literals (radii 2, 3, 4,
  6, 8, 10, 11 and 13 px). Icons are Lucide SVGs, mixed with Unicode glyphs
  (→ › ✓ ✗ ⚠ ★ ● ↻ ▾).

What already exists and is shared:

| Piece | Where | Used by |
|---|---|---|
| Page bases `SidebarPage`, `SidebarTabbedPage`, `SimplePage`, `TabbedPage` | `gui/shared/widgets/` | almost every page |
| `StageSummaryCard` + `StageAccordion` | `widgets/stage_flow.py` | QC, Cluster, Gene DE, Enrichment, Gene MA, Validation |
| `SettingsGroup`, `InfoPanel`, `StatusChip`, `DatasetOverview` | `widgets/` | various; `StatusChip` only inside `DatasetOverview` |
| `ResultsTable` (schema-driven), `ResultsTableView` (virtualised) | `shared/` | 12 files; DE only |
| `InteractivePlot` (with empty-state overlay) | `shared/plots/` | all pyqtgraph plots |
| Top bar, workflow sidebar, one-line status bar, collapsible output log | `shared/top_bar.py`, `workflow.py`, `output_panel.py` | the main window (this branch) |

So the framework does not need a rewrite. It needs a few missing pieces and
fixed rules for where things go.

## Decision

### 1. The application frame (every workspace)

```
┌──────────────────────────────────────────────────────────────────────┐
│ Top bar: logo · workspace tabs · project ▾ · settings · help · ─ □ × │
├──────────────┬───────────────────────────────────────────────────────┤
│ Dataset      │ Page header: title · one-line purpose · status chip   │
│ context      ├──────────────────┬────────────────────────────────────┤
│              │ Settings panel   │ Results area                       │
│ Workflow     │ (layout C only)  │ (results toolbar, plot/table/tabs) │
│ steps        │                  │                                    │
│              ├──────────────────┴────────────────────────────────────┤
│ Open study   │ Page action bar: ← Previous · secondary · Continue →  │
│ folder       │                                                       │
├──────────────┴───────────────────────────────────────────────────────┤
│ Status line                              progress · Output · CPU/RAM │
└──────────────────────────────────────────────────────────────────────┘
```

Each region has one job:

| Region | Shows | Component |
|---|---|---|
| Top bar | Workspaces, project, settings, help, window buttons | `TopBar` (done) |
| Dataset context | Project · study, cells × genes, the DE run where there is one | `DatasetContext` (new) |
| Workflow steps | The workspace's steps in groups, with done ticks; hidden where a workspace has no steps | `WorkflowSidebar` (done) |
| Open study folder | Opens the study's (or project's) folder in the file manager; no file tree | `WorkflowSidebar` (done) |
| Page header | Step title, what it does in one line, status chip | `PageHeader` (new) |
| Settings panel | Analysis settings as summary cards; the Run button pinned at its foot | `SidebarPage` sidebar + `StageSummaryCard` (exist) |
| Results area | Results toolbar over plots, tables, tabs | `ResultsToolbar` (new), `ResultsTable`, `InteractivePlot` (exist) |
| Page action bar | Previous step, page-level secondary actions, Continue to the next step | `PageActionBar` (new) |
| Output | The log, in its own window, opened from the status bar; the button turns red when a failure is logged | `OutputPanel` (done) |
| Status line | Workspace status, progress of a run, Output button, CPU/RAM | `StepStatusPanel` in the status bar (done) |

### 2. Three page layouts

All three are the existing bases plus two optional slots, `header` and
`action_bar`, so a page opts in without being rebuilt.

- **A. Overview**: single column, content from the top (not centred).
  Dataset and project summaries, confirmation screens. Base: `SimplePage`.
  Pages: Load Data (scRNA, DE), Meta Select Studies, Decontaminate, both
  Methods pages, Home.
- **B. Data exploration**: a compact context panel beside a searchable,
  filterable table. Base: `SidebarPage`. Pages: Gene Names, Inspect, Marker
  Check, Subset, and Project (with a stage indicator; section 5).
- **C. Analysis workspace**: settings and status on the left, interactive
  results on the right. Base: `SidebarPage` / `SidebarTabbedPage`. Pages: QC,
  Cluster, Gene DE, Pathway DE, Enrichment (DE, Meta), Gene MA, Validation,
  Methods comparison, Figures.

### 3. Rules

1. **Title.** Every page has a `PageHeader`. Its title is the step name in
   the workflow sidebar, word for word. The purpose line is one sentence of
   plain prose. No other title mechanism stays.
2. **One primary action per page.**
   - Layout C: the Run button is pinned at the foot of the settings panel.
     A card may keep its own stage action (QC's Filter, Doublets) as a
     `PrimaryButton` inside the card.
   - Layouts A and B: the page action bar holds the primary action.
3. **Next step.** Every workflow page has "Continue to <next step> →" at the
   right of its action bar, enabled once the step is complete (the existing
   `mark_step_complete`). Optional steps say so and allow skipping. The
   copied Continue blocks go.
4. **Status vocabulary.** Four states everywhere, the same chip and the same
   icons in cards, the sidebar and the page header: Completed, Not run,
   Optional, Needs attention. DE and Meta cards call `set_completed` like QC
   and Cluster.
5. **Card summaries state the settings.** A collapsed card shows the values
   in use (for example "≥ 200 genes · ≤ 20% mito"), not "Edit".
6. **Preview is not applied.** Where a page previews an effect (QC
   filtering), the header chip and the card say "Preview" until it is
   applied.
7. **Tables.** One style: `ResultsTable` or `ResultsTableView`, no
   gridlines, a hover highlight, no alternating rows, a fixed row height.
8. **Icons.** Lucide SVGs only; Unicode arrows and ticks are replaced.

### 4. Design tokens

A new `gui/shared/tokens.py`, read by the stylesheet and the page bases:

- Spacing: 4, 8, 12, 16, 24 px. Nothing else.
- Radii: 4 (inputs, chips), 6 (buttons, tabs), 8 (cards).
- Control height: 32 px for buttons, inputs and combos; 28 px table rows.
- Type: the existing font ladder, with four named roles (page title, section,
  body, caption) instead of per-widget sizes.
- Colours: the existing palettes. The dark palette moves to slate tones and
  borders get lighter; both themes stay.
- Tabs: flat, with an active underline.

### 5. The Project workspace

Project is different from the analysis workspaces. Its five steps
(Project, Studies, Data, Shared Atlas, Review; ADR-002) all show the same
content, the studies table with a details panel below it. Only the page's
left panel changes: `ProjectWorkspace._side_stack` holds one panel per step
(`gui/project/workspace.py:178`). Moving between steps is navigation
without new content.

**Decision.** One Project page, with no workflow sidebar:

- **Page header**: "Project setup", one line of purpose, and the readiness
  chip ("3 of 5 ready for meta-analysis").
- **Stage indicator**: a compact horizontal row of the project's stages,
  each ticked when done: Add studies · Import data · Shared atlas
  (optional) · Study analysis · Review. A stage is a link to its help page,
  not a page of its own.
- **Studies table**: Add study, search, status filters, and the existing
  row menu. Only independent studies and their subsets are listed. The
  atlas (`_master`) is not a row.
- **Context panel** (right): the selected study's details (the four
  panels now under the table, stacked) and its actions (Add data, Open in
  scRNA / DE / Meta / Figures, Open folder, Remove).
- **Shared atlas section** under the studies table, marked Optional: genes
  shared by all studies, atlas size, Create / rebuild, Open atlas (in
  scRNA), Propagate labels. (First placed in the context panel; moved
  because the atlas belongs to the project, not to the selected study,
  and below the study's details it was out of sight.)
- **Next action**: the action bar shows the one recommended next action
  for the project's state, and "Continue to Meta-analysis →" once two
  studies are ready.

| Project state | Next action |
|---|---|
| No project open | Create or open project (the existing welcome page) |
| Fewer than two studies | Add study |
| A study without data | Add data to it |
| All studies have data, none analysed | Open the first unprocessed study in scRNA |
| Atlas built, not annotated | Open atlas in scRNA |
| Atlas annotated, labels not on the studies | Propagate labels |
| Studies without DE results or pseudobulk counts | Open the first in DE |
| Two or more studies ready | Continue to Meta-analysis |

Two ready studies come before the atlas rows: the atlas is optional, and
its labels only matter to DE that has not yet been run.

Project selection, creation and recent projects are already in the top
bar's project menu, which replaces the Project step's panel.

This is layout B (table plus context panel) with one extra slot, the stage
indicator, so it is not a fourth layout.

**Audit: what is kept, moved or new.**

| Today | After |
|---|---|
| Step 1 panel: open, create, recent projects | Top bar project menu (done); the welcome page when no project is open |
| Step 2 panel: Add study, Remove study, counts | Table header (Add study); row menu and context panel (Remove) |
| Step 3 panel: Add Data menu (h5ad, RDS, CSV, GEO, assemble), studies missing data | Context panel (Add data); the next action names a study without data |
| Step 4 panel: Create atlas, gene overlap, Propagate labels | Shared atlas section, under the table |
| Step 5 panel: status filter list, Go to Meta-Analysis | Filter chips on the table (the `filter_chip` role exists); action bar Continue |
| Details panel: four `InfoPanel`s in a row under the table | Context panel, stacked; this ends the wrapping of their values |
| `_master` as a table row | Shared atlas section |
| `project_progress()` completion rules (`project_workflow.py`, Qt-free, tested) | Kept; they drive the stage ticks |
| F1: one help page per step | F1 opens the Project overview; each stage links to its page |

**New logic.** Two of the next actions need facts that are not read
today: whether the atlas is annotated and whether its labels are on the
studies. Both are column names in an h5ad's `obs` (`cell_type` in the
atlas, `cell_type_atlas` in each study). Reading the column names alone
with h5py is quick, but it is a read of every study file on each refresh.
`next_action(progress)` goes in `project_workflow.py`, beside the rules it
uses, and is tested there.

**Cost.** One pull request, after the framework components (migration
stage 1), because it uses the page header, action bar and status chip.

- `gui/project/workspace.py` (1,217 lines): the five step panels and their
  stack (about 230 lines) go; the context panel and atlas section are
  mostly the existing details panel and atlas panel moved. Net change
  about +300 / −350 lines.
- `project_workflow.py`: the stage list and `next_action`, plus the two
  atlas facts: about +80 lines.
- A small `StageIndicator` widget, shared so other workspaces could use it:
  about 120 lines.
- `main.py`: Project stops installing workflow steps (the sidebar is
  already hidden for a workspace without steps): about 30 lines.
- Tests: `test_project_workflow.py` (the rules; mostly unchanged, new
  cases for `next_action`) and the Project UI tests.
- Help: the five Project pages (`help/content/project/`) describe the
  step panels and their screenshots. They need rewriting and new
  screenshots. ADR-002 is amended.

Comparable in size to one of the expensive pages in stage 4.

**Decided (2026-11-30).**

1. **Subsets stay in the studies table**, marked "subset of X" under the
   study they were cut from. A subset is a dataset you analyse and pool like
   a study (meta-analysis readiness already counts it); the atlas is not,
   which is why only the atlas moves out.
2. **No "Study settings" page.** The context panel has "Samples and
   conditions…", which opens the study in scRNA Inspect, where the mapping
   is set. Nothing new is built.
3. **The atlas facts are read, with a cache.** Only the `obs` column names
   are read (h5py, no data), and each file's answer is kept until its
   modification time changes, so a refresh reads only files that changed.
   The studies are checked for `cell_type_atlas` only once the atlas is
   annotated.

## Migration

Each stage is its own pull request. No analysis code changes. Tests pass at
each stage, and each page is checked in the running app.

0. **Tokens and theme clean-up.** `tokens.py`; remove the unused roles; add
   the two missing ones; one table style; flat tabs; the slate palette.
   Done in #128, except the named type roles: font sizes are still the
   ladder in `theme.py`, written per rule.
1. **Components.** `PageHeader`, `PageActionBar`, the four step states on
   `StatusChip`, the dataset context in the workflow sidebar; the header /
   action bar slots in the page bases. Each lands with a user, so none is
   unused code: Decontaminate takes the header and action bar, the two Load
   Data pages move their Continue onto the action bar. `ResultsToolbar` is
   built with the Cluster page, its first user (stage 4).
2. **Cheap pages** (already on a base; add header and action bar): Load Data
   (both, content moved to the top; Continue is already in the action bar),
   Methods (both),
   Enrichment (both), Validation, Pathway DE, Subset, Comparison, and the
   Figures base (one change covers about 20 figure pages).
3. **Medium**: Gene Names (columns "Original name" and "Harmonised symbol";
   completed actions shown apart from available ones), Marker Check, Meta
   Select Studies (onto a base). Project is its own PR (section 5), after
   stage 1.
4. **Expensive**, one PR each:
   - Inspect: remove the duplication between the summary panel and the four
     metric cards; keep the mapping panel and the samples table.
   - QC: filter values in the card summaries; preview versus applied.
   - Cluster (with Annotate): `ResultsToolbar` (from its UMAP toolbar),
     legend, resizable panel.
   - Gene DE: the run bar becomes part of the dataset context.
   - Gene MA.

## Not decided here

- Whether the light theme stays the default.
- Wording of each page's purpose line.
