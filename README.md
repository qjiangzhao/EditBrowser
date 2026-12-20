<p align="center">
  <img src="editbrowser/assets/app_icon/editbrowser_256.png" alt="EditBrowser logo" width="128">
</p>

<h1 align="center">EditBrowser</h1>

EditBrowser is a desktop genome browser in which you can edit gene models.

> [!IMPORTANT]
> **We are looking for collaborators to test the gene editing module.** If you have a
> gene curation project, **try EditBrowser on your own data and tell us what works and
> what does not.** We provide user support while you test, and your feedback will
> shape the module. The author list of our paper is still open.

**Key features**


- **Super fast** Scrolls and zooms smoothly, even through very deep BAM files under a 1 Mbp view window.
- **Edit gene model** Manual curation gene models
- **Curate genes together with others** Share the work through a shared folder, with no server.
- **Load online genomes** Load genomes and tracks from public sources (UCSC,
  GenArk, track hubs, any web address) or straight from your own server or cluster
  over ssh, without downloading whole files.


It grew out of rvmap, the Map to Reference module of
[RepeatViewer](https://github.com/qjiangzhao/RepeatViewer). rvmap was written by
[Abdullah El-nagish](https://github.com/aelnagish).

[![Editing a gene model over RNA-seq coverage and reads, with the Curate tab listing the genes to check](docs/images/curate_video.png)](https://www.youtube.com/watch?v=lqp_8t5fJO0)

▶ [Watch the video on YouTube](https://www.youtube.com/watch?v=lqp_8t5fJO0) (click the picture or this link).

- [What it does](#what-it-does)
- [Install](#install)
- [Start the app](#start-the-app)
- [Open a genome and tracks](#open-a-genome-and-tracks)
- [Move around](#move-around)
- [Edit gene models](#edit-gene-models)
- [Check genes](#check-genes)
- [Curate as a team](#curate-as-a-team)
- [Sessions](#sessions)
- [Help inside the app](#help-inside-the-app)
- [Files the app writes](#files-the-app-writes)
- [For developers](#for-developers)
- [Licence](#licence)
- [Citation](#citation)

## What it does

**Browse**

- Genomes as FASTA (plain or bgzip), UCSC `.2bit` or GenBank.
- Annotations as GFF3, GTF, BED, bigBed and bigGenePred, also bgzip-compressed and
  indexed with tabix.
- Short-read and long-read alignments (BAM; SAM and CRAM are converted to BAM).
  Reading, laying out and drawing the reads is done in compiled Rust, so BAM files with
  more than 10,000 reads over each base still scroll smoothly. Mismatches, insertions,
  deletions and splices show at any zoom.
- Coverage (bigWig, bedGraph), variants (VCF), ChIP-seq peaks (narrowPeak, broadPeak,
  gappedPeak), methylation (bedMethyl, and base modifications in BAM files), repeats
  (RepeatMasker `.out`, coloured by TE class), PAF and BLAST tabular alignments, and
  MAF genome alignments.
- Genomes, tracks and track hubs from the web, by address or from the UCSC and GenArk
  genome lists.
- Genomes and tracks loaded from your own server or cluster over ssh (`sftp://`), with
  folder browsing and bookmarks. Only the parts of indexed files you look at are read.
- Several genomes as tabs of one window, and two genomes side by side with linked
  navigation.
- Images of the view as PNG, PDF or SVG.

**Gene Edit**

- Edit gene models from any GFF3, GTF, GenBank, bigGenePred or BED12 file. Edits go to
  a copy; the original file is never changed.
- Drag exon edges (they snap to read and annotation evidence), add, delete, split and
  merge exons, add transcripts and genes, set or predict the CDS.
- Suggested fixes from RNA-seq reads, isoforms predicted from the reads, and models
  from other annotation tracks, each applied with a double-click.
- Checks on every transcript: splice sites, CDS frame, start and stop codons, read
  support, protein matches (miniprot) and BUSCO genes.
- Undo, redo and a full edit history per gene, kept across restarts and crashes.
- Team curation through a shared folder (for example Dropbox or a network drive), with
  no server and no accounts.

EditBrowser does not map reads, assemble genomes or predict genes from scratch. Make
the BAM and annotation files with your usual tools, then open them here.

## Install

There are two ways: [install the pre-built app](#install-with-pre-built-binary-files)
(nothing else to install), or [install from source](#install-from-source).

### Install with pre-built binary files

| Your computer | Download | Then |
| --- | --- | --- |
| Mac with Apple silicon (M1 or newer) | [EditBrowser-1.1.0-macOS-arm64.dmg](https://github.com/qjiangzhao/EditBrowser/releases/download/v1.1.0/EditBrowser-1.1.0-macOS-arm64.dmg) | Open it and drag EditBrowser to Applications. The first time, right-click the app and choose Open (the app is not signed). |
| Windows 10 or 11, 64-bit | [EditBrowser-1.1.0-Windows-x64.zip](https://github.com/qjiangzhao/EditBrowser/releases/download/v1.1.0/EditBrowser-1.1.0-Windows-x64.zip) | Unzip it and run `EditBrowser.exe`. If Windows warns about an unknown publisher, choose More info, then Run anyway. |
| Linux, x86_64, glibc 2.34 or newer (Ubuntu 22.04, Debian 12, Rocky or RHEL 9 and newer) | [EditBrowser-1.1.0-x86_64.AppImage](https://github.com/qjiangzhao/EditBrowser/releases/download/v1.1.0/EditBrowser-1.1.0-x86_64.AppImage) | `chmod +x EditBrowser-*.AppImage`, then run it. Where FUSE is missing (common on clusters), add `--appimage-extract-and-run`. |

On an Intel Mac or an older Linux (Ubuntu 20.04, CentOS 7, Rocky 8), install from
source with conda.

Not sure which Linux you have? Run `ldd --version`: the first line ends with the glibc
version.


> **The apps are not signed.** EditBrowser is not registered with Apple or Microsoft,
> so the first time you open it the system warns you and blocks it. This is expected;
> allow it once and it opens normally afterwards:
>
> - **macOS**: Open System Settings › Privacy
>   & Security, scroll down and click Open Anyway next to the EditBrowser message.
>   Or run `xattr -dr com.apple.quarantine /Applications/EditBrowser.app` in a terminal.
> - **Windows**: when "Windows protected your PC" appears, click More info, then
>   Run anyway.
> - **Linux**: no warning; just make the AppImage executable with `chmod +x`.



### Install from source

#### Install with conda

Conda brings its own Python and Rust and needs no admin rights. You need
[conda](https://docs.conda.io/projects/conda/en/latest/user-guide/install/) or
[mamba](https://mamba.readthedocs.io) (Miniforge has both).

Linux and macOS, in a terminal:

```bash
conda create -n editbrowser -c conda-forge python=3.11 rust git -y
conda activate editbrowser
git clone https://github.com/qjiangzhao/EditBrowser.git
cd EditBrowser
python EditBrowser.py
```

Windows: first install the
[Visual Studio C++ build tools](https://visualstudio.microsoft.com/visual-cpp-build-tools/)
(choose "Desktop development with C++"), which Rust needs. Then run the same lines in
the Miniforge or Anaconda Prompt:

```bat
conda create -n editbrowser -c conda-forge python=3.11 rust git -y
conda activate editbrowser
git clone https://github.com/qjiangzhao/EditBrowser.git
cd EditBrowser
python EditBrowser.py
```

To start EditBrowser again later, on any system:

```bash
conda activate editbrowser
cd EditBrowser
python EditBrowser.py
```

#### Install without conda

You need Python 3.10 or newer, Git, and Rust from [rustup.rs](https://rustup.rs).

**Linux and macOS**: on Debian or Ubuntu also run `sudo apt install python3-venv`. On an
Apple silicon Mac, use a native (arm64) Python; an Intel Python running under Rosetta
is much slower.

```bash
git clone https://github.com/qjiangzhao/EditBrowser.git
cd EditBrowser
./EditBrowser.py
```

**Windows**: also install the Visual Studio C++ build tools that the Rust installer
asks for. Then get the code with `git clone https://github.com/qjiangzhao/EditBrowser.git`
and double-click `EditBrowser.bat` in the EditBrowser folder.

## Open a genome and tracks

- **A genome**: File › Open genome… (⌘O / Ctrl+O), or drop the FASTA on the window. A
  `.fai` index is made beside it the first time.
- **Tracks**: File › Add tracks… or Tracks › Add track…, or drop files on the window.
  BAM files need a `.bai` or `.csi` index; Tools › samtools can sort and index them.

For a BAM file, right-click the track for coverage, splice junctions and read
options. Coverage is built once and kept beside the BAM as a bigWig file.

### From the web or your own server

File › Open from the web… (⇧⌘O), or the globe button in the top bar, opens one window
with a **Genome** tab and a **Tracks** tab. Each tab has two parts:

- **Public**: pick a genome from the Common genomes cards, search all UCSC and GenArk
  genomes, browse their online tracks, or paste any web address of a FASTA, `.2bit`,
  track file, track hub, assembly hub or UCSC link.
- **Private, your own server (ssh)**: open genomes and tracks that sit on a server or
  an HPC cluster, such as BAM files from a mapping run, without copying them first.
  Pick a server (any host from your `~/.ssh/config`, or a new `name@server` address),
  browse its folders, bookmark the ones you use, and add the files. Addresses look like
  `sftp://name@server/path/to/reads.bam`. EditBrowser uses your own `ssh`, so your keys,
  agent and jump hosts work as usual. When the server asks for a password or a one-time
  code, a sign-in window asks you; these are never stored. Download… copies files and
  their index files to your computer.

For indexed files (BAM, bigWig, bigBed, tabix, indexed FASTA) only the parts you look
at are fetched, and they are kept in a local cache, so going back to a place is fast.
Nothing is ever written on the server.

<p align="center">
  <img src="docs/images/web_windows.png" alt="Left: the Open from the web window with common genomes (Public), your own server (Private) and an address box. Right: the Files on a server window." width="100%">
</p>

## Move around

- Scroll or pinch to zoom at the mouse. Swipe sideways, or hold Alt (⌥) and scroll, to
  move along the sequence. Double-click to zoom in.
- Type a position (`chr1:10,000-20,000`) or a gene name in the position box at the top.
- Drag on the ruler to mark a region; press S to zoom to it, B to bookmark it.
- The side panel on the right has tabs for Browse (genome, tracks, sessions),
  Bookmarks, Display (read layout, colours, marks on reads), Find (names and sequence),
  Curate and Team. ⌘1 to ⌘6 switch between them.
- Hover anything for details. Right-click a track, read or feature for its options.

## Edit gene models

1. Add a GFF3 or GTF file and choose **View and edit** (or right-click its track ›
   Edit gene models). A copy, `<name>.gb_curated.gff3`, opens as a new track under the
   original. All edits go to this copy.
2. Load the evidence: RNA-seq and long-read BAM files, protein alignments, other gene
   predictions.
3. Click a transcript. The Curate tab shows its name, status and any problems, and a
   list of the genes with problems.
4. Fix the model:
   - Alt+drag (⌥+drag) an exon edge. It snaps to read and annotation edges nearby;
     add Shift for a free drag.
   - Right-click the transcript for exon, CDS and transcript actions.
   - Right-click a read or a feature on another track to start a new gene from it,
     add it as an isoform, or give its ends to the selected exon.
   - Double-click a suggested fix, a predicted isoform or another track's model on the
     Curate card to apply it.
5. Approve the gene (⌥A) and go to the next one (⌥J).

⌘Z / Ctrl+Z undoes, step by step. Every edit is kept in a history file beside the copy,
so undo also works after a restart or a crash. ⌘S / Ctrl+S saves the copy; it is
also saved when the track or window closes. Genes you did not touch are written back
unchanged.

## Check genes

The Curate tab lists the genes with problems. The checks cover:

- splice sites other than GT-AG, GC-AG and AT-AC, a CDS that is not a whole number of
  codons, a missing start or stop codon, a stop codon inside the CDS;
- introns and exon edges that the reads do not support, and isoforms the reads show
  but the gene lacks;
- disagreement with aligned proteins of related species (align them with miniprot and
  add the GFF as a track);
- BUSCO genes that are fragmented, duplicated or missing (Tools › BUSCO…).

Help › Gene checks explains each warning.

## Curate as a team

Team curation needs only a folder that everyone can reach, such as Dropbox, a network
drive or a shared disk. There is no server and there are no passwords; the team works
on trust.

1. One person opens the annotation for editing, then in the Team tab chooses **Start a
   team project…**: their name, the block size and the shared folder. This person is
   the manager and gives out the curators' names.
2. Each curator chooses **Join a team…**, picks their name and their own local folder.
   Every member needs their own local folder, also on a shared computer.
3. Curators take blocks of genes for themselves and edit as usual. Anyone may change
   any gene.
4. **Sync** sends your changes and gets everyone else's. Genes and progress move only
   when you Sync. When two people changed the same part of a gene differently, both
   versions are kept as two transcripts until one is chosen.
5. The manager confirms genes, and can restore the whole team to an earlier save
   point from History.

Help › Manual › Q&A: team gene curation answers the common questions.

![The Team tab and the Progress window: genes approved by each member, over time and by block](docs/images/team.png)

![The Team History window: every Sync and restore point, who made it, and the gene changes it carried](docs/images/team_history.png)

## Sessions

A session keeps the tracks, the place in view and the bookmarks. One is saved
automatically beside the genome. File › Save Session… saves a named copy, by default
as `<genome>_session.ebsession`, and the Sessions list in the Browse tab reopens it.

Sessions also work with IGV and JBrowse 2. Save Session… can write an IGV session
(`.xml`) or a JBrowse 2 session (`.jbrowse`) instead. IGV and JBrowse open them with
the tracks they can read, and EditBrowser reopens them in full, because its own
settings are kept inside the file. File › Open Session… also opens sessions saved by
IGV or JBrowse 2, and UCSC saved settings files. A session with files from your own
server (`sftp://`) can only be saved as an EditBrowser session. Older `.ebgb` and
`.rvgb` sessions still open.

## Help inside the app

- Help › Manual: how to do things, topic by topic.
- Help › Shortcuts (⌘/ or Ctrl+/): every key and mouse shortcut.
- Help › Gene checks: what each check means.
- Help › Colour and symbol scheme: what the colours and marks on tracks mean.

The Display tab › Colours offers a colour-blind safe scheme. Settings (⌘,) has light and dark
themes.

## Files the app writes

Beside your data, never inside the original files:

| File | When |
| --- | --- |
| `<genome>.fai` | opening a FASTA |
| `<genome>_browser.ebsession` | the automatic session of a genome |
| `<genome>_session.ebsession` (or `.xml`, `.jbrowse`) | a session saved with File › Save Session… |
| `<bam>_rv.bw`, `<bam>_rv.junctions.bed` | coverage and splice junctions of a BAM |
| `<name>.sorted.bam` and its index | converting SAM or CRAM |
| `<name>.gb_curated.gff3` | the edit copy of an annotation |
| `<name>.gb_curated.gff3_history_db.sqlite` | the edit history of that copy |
| `<team>_team_history_db.sqlite` | the team's shared file, in the shared folder |

Keep an edit copy and its history file together when you move them.

## For developers

```
EditBrowser.py        launcher: sets up .venv, builds the Rust helpers, starts the app
editbrowser/          the app (PySide6): backends/ reads files, widgets/ draws
genome_vcs/           version history and merging of gene models (see SPEC.md)
rust/                 editbrowser_rs: BAM reading, coverage, read layout and drawing
tests/                pytest suite
```

Run the tests with the project's environment:

```bash
.venv/bin/pip install -e ".[dev]"
QT_QPA_PLATFORM=offscreen .venv/bin/python -m pytest tests
```

Rebuild the Rust helpers after changing `rust/src` with `rust/build.sh`. More in
[rust/README.md](rust/README.md).

## Licence

EditBrowser is free software, released under the GNU General Public License,
version 3 or any later version. See [LICENSE](LICENSE) for the full text.

## Citation

If you use EditBrowser in your work, please cite the software through Zenodo:

> Jiangzhao Qian, Abdullah El-nagish, Tony Heitkam. EditBrowser: a desktop genome
> browser for editing gene models. Zenodo. https://doi.org/10.5281/zenodo.25288114

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25288114.svg)](https://doi.org/10.5281/zenodo.25288114)

This DOI always points to the latest release. Each release also has its own DOI,
listed on the [Zenodo page](https://doi.org/10.5281/zenodo.25288114), if you need to
cite the exact version you used. A paper describing EditBrowser is in preparation.
