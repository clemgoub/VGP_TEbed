# GenomeArk deposition tracker for VGP repeat annotations

Design note, version 5, 2 December 2026 (snapshot of the two references taken 2026-11-30T18:56:47Z; the figures of the view without a reference come from the snapshot of 1 December 2026). Version 3 added a second reference assembly (the version used by most tools) next to the accession of the freeze table. Version 4 adds a view without a reference, in which cells are coloured by collection (GenBank, RefSeq, ToLID) and shaded by version. Version 5 adds the re-run lists by tool.

## Purpose

One page that the VGP annotation group can open to see, for each of the 579 assemblies of freeze 1.3, which repeat annotation products are on GenomeArk, which assembly accession each one was run on, and whether it can be compiled into the summary track on the freeze assembly.

## Files

- `tracker/build_tracker.py`: the builder (Python standard library only).
- `tracker/tracker_products.tsv`: the product definitions, one row per product.
- `tracker/tracker_template.html`: the page template.
- `tracker/test_tracker_page.js`: page checks run with node and jsdom.
- Build output (`site/`, not committed): `index.html`, the page, one self-contained file; `deposition_status.tsv`, one row per reference, assembly, product and deposit; `version_mismatches.tsv`, one row per reference, assembly and accession other than the reference; `reference_versions.tsv`, one row per assembly with the freeze-table accession and the most used version; `accession_versions.tsv`, one row per assembly version that holds a deposit; `version_conflicts.tsv`, one row per pair of versions of one assembly that both hold a deposit; `rerun_lists.tsv`, one row per reference, tool and assembly whose deposit is missing or not usable; `snapshot_listing.tsv`, the bucket listing, passed as `--previous` to the next build for the change log.

## What the page shows

| Tab | Content |
|---|---|
| Overview | Counts per product and status, usable annotations by lineage, a tool-set selector (how many assemblies have all selected products usable), sequence-name style and header versions of the files |
| Assemblies | The assembly by product grid, with search, lineage and status filters, sorting, optional library and legacy columns, TSV download. A click on a cell opens the evidence: accession, assembly comparison, file link, date |
| Assembly version mismatches | One row per assembly and non-freeze accession with the sequence-level comparison and the resulting status, with filters by status, tool and product kind; freeze accessions superseded or suppressed at NCBI; deposits that match no freeze assembly |
| Re-run lists by tool | For one tool, the assemblies to run again or to check, with the accession to run on; TSV and accession-list downloads. See "Re-run lists by tool" below |
| Deposits and changes | Files added, removed or modified since the previous snapshot; deposits by month |
| Definitions | The rules below, as shown to readers |

Under the third position of the switch (no reference), the Overview counts deposits by collection, the cells of the Assemblies tab are coloured by collection and shaded by version, and the mismatch tab becomes "Version conflicts". See "View without a reference" below.

## Reference assembly

Every status is relative to a reference accession. A switch at the top of the page chooses between two:

- **Accession in the freeze table.** The `Accession` column of `VGP_freeze1.3_04-20-26.csv`, the 579-row table stored on GenomeArk in `downstream_analyses/repeats/systematic_annotations/RepeatModeler-v2.0.8/`. All its accessions are GenBank (`GCA_`). RM2 2.0.8 was run from this table. The table can change; the builder reads it at each run.
- **Version used by most tools.** The assembly version on which the largest number of tools deposited a current product. Accessions with the same nuclear sequences (a GenBank accession and its RefSeq twin) count as one version, each tool counts once, a tie goes to the latest release, and a file named by ToLID counts for the version that holds most of its sequence IDs.

The rows of the page are the assemblies of the freeze table in both cases.

## View without a reference

The third position of the switch, "none (colour by collection and version)", takes no accession as the reference and computes no status. Each row is still an assembly of the freeze table, and a cell shows where the product was deposited. Legacy runs are left out.

- **Colour = collection.** The colour gives the collection of the name that the file carries: a GenBank accession (GCA), a RefSeq accession (GCF), or a ToLID.
- **Shade = version.** Among the versions of the row that hold a deposit, the newest is the darkest and older ones are lighter. A row in one colour and one shade has every product on the same accession.
- **One version, two collections.** Accessions with the same nuclear sequences count as one version, as for the most used version, so a GenBank accession and its RefSeq twin have the same shade in two colours. The mark `=` goes on the cells of the collection that fewer products of that version use. Those files are on the same nuclear sequences as the others; only the sequence names differ.
- **Separate assemblies.** The mark `◆` goes on a deposit made on a separate assembly of the species (another accession number, outside the NCBI revision history of the table accession). A lighter shade alone would suggest an older version of the same assembly.
- **ToLID-named files.** The name carries no version. The file takes the shade of the version that holds most of its sequence IDs (marked `id`, or `id*` when several versions hold them equally), and `?` when none does.
- **Two versions for one product.** The cell is split in two halves.
- The "Deposits named by" column lists the accessions and ToLIDs of the row with their colours, so the shades can be read without the legend.
- The freeze table still gives the species names and lineages, and it groups the versions of one assembly: an accession belongs to an assembly when it is in the NCBI revision history of the table accession, or when NCBI gives it the same species. The accession in the table carries a "freeze table" tag and has no other effect.
- Deposits that match no freeze assembly are listed as rows of their own.

### Version conflicts

An assembly has a conflict when its current deposits are on more than one version. The "Version conflicts" tab has one row per pair of such versions; A is the version released first. The builder compares the two versions with the record-by-record comparison of the status rules, applied in both directions, and each row states:

- whether the two accessions are versions of one assembly (both in the NCBI revision history of the freeze-table accession, or same accession number); otherwise the tracker treats them as separate assemblies of the species;
- the share of the nuclear bp of each version that lies in sequence records found in both;
- the sequences that have another accession version in the other assembly, and the sequences found in one version only;
- whether one version holds every nuclear sequence of the other. If it does, an annotation made on the larger version covers the smaller one once the further sequences are dropped. If neither does, an annotation made on one version does not cover the whole of the other.

The same sentences are written to the `explanation` column of `version_conflicts.tsv`.

### Snapshot, no reference

- 627 versions hold a deposit, for 577 freeze assemblies: 528 assemblies have all deposits on one version, 48 on two and 1 on three (mCanLup2). One further row is the NGSEP run that matches no freeze assembly (mCanLor1).
- 49 assemblies have a conflict, in 51 pairs of versions. 39 pairs are versions of one assembly and 12 are separate assemblies of the species.
- In 27 pairs the two versions share no sequence record. In 22 neither version holds every nuclear sequence of the other. In 2 one version holds every nuclear sequence of the other (T2T-MFA8v1.0 and mCasCan1).
- RM2 2.0.8, EDTA and Pantera are together on one version for 390 assemblies. For 24 more, the three exist but only across several versions.
- 171 assemblies have at least one deposit marked `=` (a GenBank/RefSeq twin of the version the other deposits are on). 2 freeze assemblies have no current deposit.

## Definition of usable

An annotation is usable when it can be compiled into the summary track across the whole reference assembly on the UCSC browser: every nuclear sequence of the reference accession is the same record in the assembly the tool ran on. A difference limited to the mitochondrial (organelle) record is accepted.

| Status | Rule | Usable |
|---|---|---|
| direct | Same accession as the reference. A ToLID-named file is direct when its sequence IDs include every chromosome of the reference accession | Yes |
| equivalent | Other accession in which every nuclear sequence of the reference assembly is the same accession.version record (typically the RefSeq twin). Organelle records may differ; the run assembly may hold further sequences, which are dropped | Yes, after GenBank/RefSeq renaming where needed |
| near equivalent | Other version; at least 99% of reference nuclear bp in unchanged sequences, but nuclear sequence was added or revised | No |
| partial | Other version; less than 99% | No |
| incomplete | ToLID-named file with sequences of the reference accession but not all of its chromosomes | No, until checked |
| not comparable | No nuclear sequence shared | No |
| absent | No file | |

The comparison reads the NCBI sequence records of both assemblies. A record with the same accession.version and length in both is the same sequence. Sequences that differ are also checked for a same-length counterpart under another accession; this is reported as a separate figure and does not change the status.

Two further checks read the files themselves. For accession-named annotation files, the first and last 64 kb are read and the sequence IDs are looked up in the freeze assembly and its twin (a spot check). ToLID-named files (NGSEP) are read in full, because the name carries no assembly version.

## Re-run lists by tool

The "Re-run lists by tool" tab gives, for one tool, the assemblies on which the tool has to be run again and the accession to run it on. That target is the reference accession chosen with the switch, so the list changes with the reference. Without a reference the tab shows no list.

The list uses the genome annotation of the tool where one is deposited for the assembly, and its library otherwise. Legacy runs are left out. The status of that deposit gives the action:

| Action | When |
|---|---|
| none | status direct or equivalent (usable) |
| rerun | status near equivalent, partial or not comparable: the deposit is on another version or assembly |
| check | status incomplete (ToLID-named file lacking chromosomes of the reference), unverified or unknown |
| run | the tool has no current deposit for the assembly |

The tab has a summary table with one row per tool (usable, re-run, check coverage, no deposit), a tool selector, an action filter, a search box and two downloads: the list as TSV, and the target accessions as plain text.

`rerun_lists.tsv` holds the same rows for every tool and both references. Assemblies whose action is "none" are not written. Its columns are `reference`, `tool`, `tool_label`, `assembly_id`, `lineage`, `scientific_name`, `english_name`, `genome_size_bp`, `target_accession`, `ran_on`, `status`, `action`, `judged_product`, `deposited_products`, `note` and `url`.

The rule is written twice: in `tool_state()` in `build_tracker.py` and in `toolState()` in `tracker_template.html`. One page check compares the two for every tool, filter and reference, so a change to one needs the same change in the other.

## Snapshot, reference = freeze table

Genome annotation products, best deposit per assembly (of 579):

| Product | usable | direct | equivalent | near equivalent | partial | incomplete | not comparable | absent |
|---|---|---|---|---|---|---|---|---|
| RM2 2.0.8 .out | 482 | 478 | 4 | 0 | 0 | 0 | 0 | 97 |
| EDTA gff3 | 513 | 316 | 197 | 2 | 8 | 0 | 19 | 37 |
| Pantera .out | 468 | 269 | 199 | 6 | 13 | 0 | 20 | 72 |
| FasTAN bed | 472 | 272 | 200 | 6 | 13 | 0 | 20 | 68 |
| NGSEP gff | 290 | 290 | 0 | 0 | 0 | 135 | 13 | 141 |
| FastLTR .out | 17 | 8 | 9 | 0 | 1 | 0 | 0 | 561 |

- 391 assemblies have usable RM2 2.0.8, EDTA and Pantera annotations. All 391 also have FasTAN; 213 also have NGSEP; 14 also have the FastLTR .out. The earlier census gave 367 for the trio because it paired GenBank and RefSeq accessions by matching version numbers; NCBI pairs them independently of the version number (for example GCA_009914755.4 with GCF_009914755.1).
- 288 assembly and accession mismatches: 223 usable (equivalent), 65 not (6 near equivalent, 18 partial, 39 not comparable, 2 incomplete NGSEP files in which missing chromosomes appear as another accession version).
- 175 of the mismatches differ from the freeze assembly only by an organelle record; all are counted as equivalent. None of the 6 near-equivalent cases is an organelle-only difference: in each, the freeze version adds between 1.4 and 17.1 Mb of nuclear sequence.
- NGSEP: 290 usable, 135 incomplete, 13 not comparable. All but one of the usable files also hold sequences that are not in the freeze accession and need filtering. Of the 135 incomplete files, 103 are birds; 70 cover at least 99% of chromosome bp and 24 cover less than 90%. A chromosome without any LTR call cannot be told from a chromosome that was not run, so these are not counted as usable.
- 21 of the 24 near-equivalent and partial cases reach at least 99.9% of nuclear bp when sequences with a same-length counterpart under another accession are added (mostly unplaced scaffolds that received new accessions). Their names in the files differ from the freeze names, and identity is not confirmed, so they stay not usable.
- 23 freeze accessions have a newer GenBank version at NCBI, and 2 are suppressed (mSacBil1 GCA_036850765.1, fMelZug1 GCA_049190665.1).
- 137 RM2 .out files named by the GenBank accession use RefSeq sequence IDs inside.
- 533 of 547 EDTA gff3 headers state "EDTA v2.3.1"; the directory is named EDTA-v2.3.2.
- Change log against the 16 November listing: 507 Pantera .out files added on 20 November; the 512 gzipped Pantera libraries were removed and 507 uncompressed ones added.

## Snapshot, the two references compared

Usable genome annotations (of 579 assemblies):

| | Freeze table | Most used version |
|---|---|---|
| RM2 2.0.8 .out | 482 | 455 |
| EDTA gff3 | 513 | 534 |
| Pantera .out | 468 | 499 |
| FasTAN bed | 472 | 503 |
| NGSEP gff | 290 | 301 |
| FastLTR .out | 17 | 18 |
| RM2 + EDTA + Pantera | 391 | 391 |
| ... + FasTAN + NGSEP | 213 | 213 |
| Mismatches (usable) | 288 (223) | 275 (227) |

- For 44 assemblies the most used version is not the freeze-table accession (28 mammals, 6 birds, 5 fishes, 2 reptiles, 2 amphibians, 1 invertebrate).
- In none of them is the most used version newer than the table accession: 36 are older versions, 7 are not a revision of the table accession at all, and 1 is a RefSeq accession listed with the same release.
- RM2 2.0.8 ran on the table version in 28 of the 44 and on the most used version in none. Switching the reference therefore trades RM2 for the other tools. Among the 44, the RM2 + EDTA + Pantera trio is complete for 1 with the freeze table (mCasCan1) and for 1 with the most used version (T2T-MFA8v1.0, where the newer version that RM2 ran on contains every sequence of the older one).
- With the most used version, 35 of the 44 assemblies have more usable annotations, 8 the same number and 1 fewer (mCasCan1, where the table version is a subset of the older one).

## Hosting

Recommended: GitHub Pages from the track repository, rebuilt by a scheduled workflow.

| Option | What it needs | Notes |
|---|---|---|
| GitHub Pages (recommended) | A scheduled workflow that runs `build_tracker.py` and publishes `index.html`; a workflow cache for the NCBI records and file checks | No GenomeArk credentials, no server to maintain, history in the repository. Pages on a private repository needs a paid GitHub plan; the visibility of the track repository was not checked |
| GenomeArk bucket | Someone with upload rights copying one file per refresh with content type `text/html`; agreement of the maintainers | The bucket already serves an `index.html` this way. Only here can the page list the bucket live |
| UofA web server | A directory served over HTTPS and a cron job or manual copy | Not checked |

The page is the same file in all three cases. Outside the bucket it shows the snapshot date and no live button, because the bucket listing sends no CORS header.

## Refresh

`python build_tracker.py --out out --cache cache --previous <last>/snapshot_listing.tsv` writes `index.html`, the two TSV tables, `tracker_data.json` and a new `snapshot_listing.tsv`. With a warm cache the build takes 10 to 60 s here. A first build takes about 20 minutes, most of it NCBI requests (rate limited to 4 per second) and the full read of the 440 NGSEP gff files (4.4 GB). Assembly records are refreshed weekly; sequence records and file checks are reused until the accession or the file changes.

A new tool or product is one new row in `tracker_products.tsv`.

## Limits

- The page was checked with jsdom (31 checks, including agreement of the page counts with the TSV tables under both references and in the view without a reference, agreement of the re-run lists with `rerun_lists.tsv`, and rendering from a non-bucket origin). It was also viewed in one browser (Chromium) at desktop and phone widths; other browsers were not tried. The re-run tab was viewed at desktop width only.
- The view without a reference still depends on the freeze table to decide which accessions belong to one assembly.
- A deposit is detected by file name. An empty or truncated file counts as deposited.
- The content check of accession-named files reads 128 kb per file; it cannot show that every sequence in a file belongs to the stated assembly.
- "Unchanged" rests on INSDC accession.version identity; no sequence was downloaded or compared.
- Tool versions come from directory names.
- One NGSEP run (mCanLor1) matches no freeze assembly and is listed separately.

## Open points

1. Which reference becomes the working definition of the freeze. For the 44 assemblies where the two differ, the tools are split between versions: a complete set needs RM2 2.0.8 on the most used version, or the other tools on the table version.
2. NGSEP incomplete files: whether a tolerance should apply (for example usable when at least 99% of chromosome bp is covered), or whether the NGSEP depositors can confirm that every sequence was run.
3. The 23 superseded freeze accessions: move the freeze list to the newer versions, or re-run the tools on the freeze versions.
