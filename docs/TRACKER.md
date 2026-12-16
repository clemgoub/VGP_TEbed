# GenomeArk deposition tracker for VGP repeat annotations

Design note, version 7, 7 December 2026 (the figures of the freeze-table and most-used references come from the snapshot of 2026-11-30T18:56:47Z, those of the view without a reference from 1 December 2026, and those of the five references from 7 December 2026). Version 3 added a second reference assembly (the version used by most tools) next to the accession of the freeze table. Version 4 adds a view without a reference, in which cells are coloured by collection (GenBank, RefSeq, ToLID) and shaded by version. Version 5 added the re-run lists by tool. Version 6 added the publication table as a third reference. Version 7 brings the references to five (publication table, Shujun's table, Clement's table, most used version, served by UCSC), makes the publication table the default, adds the two species that only the publication table has as rows of their own, and adds the References tab. Since 8 December 2026 the builder reads the manifest of ported RepeatModeler2 runs and skips the directory of superseded assembly versions (see "Ported runs and superseded versions"). The figures of this note predate the first ported run.

## Purpose

One page that the VGP annotation group can open to see, for each of the 579 assemblies of freeze 1.3, which repeat annotation products are on GenomeArk, which assembly accession each one was run on, and whether it can be compiled into the summary track on the freeze assembly.

## Files

- `tracker/build_tracker.py`: the builder (Python standard library only).
- `tracker/tracker_products.tsv`: the product definitions, one row per product.
- `tracker/tracker_references.tsv`: the reference definitions, one row per reference, in the order of the switch.
- `tracker/publication_table.tsv`: the accessions of the publication freeze table, one row per species, copied from the spreadsheet on 7 December 2026.
- `tracker/update_publication_table.py`: writes that file from a CSV export of the spreadsheet.
- `tracker/shujun_table.tsv`: the accessions of Shujun's table (GenBank, RefSeq, Cactus), one row per freeze assembly, copied from the spreadsheet on 7 December 2026.
- `tracker/update_shujun_table.py`: writes that file from a CSV export of the spreadsheet.
- `tracker/tracker_template.html`: the page template.
- `tracker/test_tracker_page.js`: page checks run with node and jsdom.
- Build output (`site/`, not committed): `index.html`, the page, one self-contained file; `deposition_status.tsv`, one row per reference, assembly, product and deposit; `version_mismatches.tsv`, one row per reference, assembly and accession other than the reference; `reference_accessions.tsv`, one row per assembly with the accession of every reference; `reference_versions.tsv`, one row per assembly with the freeze-table accession and the most used version; `accession_versions.tsv`, one row per assembly version that holds a deposit; `version_conflicts.tsv`, one row per pair of versions of one assembly that both hold a deposit; `rerun_lists.tsv`, one row per reference, tool and assembly whose deposit is missing or not usable; `snapshot_listing.tsv`, the bucket listing, passed as `--previous` to the next build for the change log.

## What the page shows

| Tab | Content |
|---|---|
| Overview | Counts per product and status, usable annotations by lineage, a tool-set selector (how many assemblies have all selected products usable), sequence-name style and header versions of the files |
| Assemblies | The assembly by product grid, with search, lineage and status filters, sorting, optional library and legacy columns, TSV download. A click on a cell opens the evidence: accession, assembly comparison, file link, date |
| Assembly version mismatches | One row per assembly and non-freeze accession with the sequence-level comparison and the resulting status, with filters by status, tool and product kind; freeze accessions superseded or suppressed at NCBI; deposits that match no freeze assembly |
| References | The source and date of each reference, the number of assemblies by number of distinct versions across the references, each reference compared with the selected one, the usable deposits per product and reference, and the assemblies where the references name different versions. See "References tab" below |
| Re-run lists by tool | For one tool, the assemblies to run again or to check, with the accession to run on; TSV and accession-list downloads. See "Re-run lists by tool" below |
| Deposits and changes | Files added, removed or modified since the previous snapshot; deposits by month |
| Definitions | The rules below, as shown to readers |

Under the last position of the switch (no reference), the Overview counts deposits by collection, the cells of the Assemblies tab are coloured by collection and shaded by version, and the mismatch tab becomes "Version conflicts". See "View without a reference" below.

## Reference assembly

Every status is relative to a reference accession. A switch at the top of the page chooses one of five references, in this order. The page opens on the first.

| id | Label on the page | Source of the accession |
|---|---|---|
| `publication` | Publication table (default) | Column "Accession # for main haplotype (v2)" of the freeze table prepared for the publication ("Supplementary Table 2", 581 species). Read from `tracker/publication_table.tsv` |
| `shujun` | Shujun's table | Column `GenBank_ID` of the spreadsheet "VGP TE benchmarking species". Read from `tracker/shujun_table.tsv` |
| `freeze_table` | Clement's table (freeze 1.3) | Column `Accession` of `VGP_freeze1.3_04-20-26.csv`, the 579-row table stored on GenomeArk in `downstream_analyses/repeats/systematic_annotations/RepeatModeler-v2.0.8/`. Read from GenomeArk at each build. All its accessions are GenBank (`GCA_`). RM2 2.0.8 was run from this table |
| `most_used` | Version used by most tools | Computed at each build: the assembly version on which the largest number of tools deposited a current product. Each tool counts once, a tie goes to the latest release, and a file named by ToLID counts for the version that holds most of its sequence IDs |
| `ucsc` | Served by UCSC | Computed at each build from the UCSC assembly lists. See "Served by UCSC" below |

Accessions with the same nuclear sequence records are one version, for every reference and every comparison. A GenBank accession and a RefSeq accession of one version can both be used.

`tracker/tracker_references.tsv` defines the references. The builder reads it, writes the tables from it and passes the list to the page. A new reference that comes from a spreadsheet is one row in that file and one committed table with an `assembly_id` column and an accession column. The file also lists accessions that are shown beside the references without being a position of the switch (`role` = `shown`): the `CACTUS_577_Acc` column of Shujun's table is one.

For one assembly, the builder computes the status of every deposit once per distinct reference accession. References that give the same accession share the result.

### Rows

The rows are the 579 assemblies of the freeze table, followed by the species that only the publication table has. On 7 December 2026 there are two: fXipGla1 (swordfish, `GCA_016859285.1`) and fPlaTei1 (tiera batfish, `GCA_061099485.1`). Neither has a deposit.

- The two species form a block below the 579, under the heading "In the publication table only (not in the 579-species freeze)". Sorting and filtering act inside each block.
- Every count, percentage and summary of the page is made on the 579. Where the two species matter, the page states them beside the count as "+ 2 publication-only".
- The re-run lists show them in a section of their own.
- Every table has a column `species_set` with `freeze_579` or `publication_only`, and the two species come last (last within each reference in the tables that have a `reference` column).
- When a reference has no accession for an assembly, the builder computes no status for it. The row reads "not in this reference" (for UCSC and the most used version, "no reference"), the tables carry the status `no_reference`, and the assembly is left out of the re-run lists of that reference. Shujun's table and Clement's table do not hold the two species, and they have no most used version because they have no deposit.

### Served by UCSC

Claude Science proposed the rule and the maintainer accepted it on 7 December 2026. The builder fetches two lists at each build and keeps a copy in the cache:

- `https://hgdownload.soe.ucsc.edu/hubs/UCSC_GI.assemblyHubList.txt`, every GenArk assembly hub. The file is latin-1. A clade that ends with `(L)` marks a legacy hub, which UCSC describes as outdated and superseded. Legacy hubs still load.
- `https://api.genome.ucsc.edu/list/ucscGenomes`, the native databases. A database matches an assembly only when one of its accessions is in the `sourceName` of the database.

For each assembly:

1. The candidates are the GenArk accessions found in the NCBI revision histories (every GenBank version and its paired RefSeq accession) of the accessions of the other four references.
2. The builder groups the candidates into versions with the same comparison as everywhere else: accessions with the same nuclear sequence records are one version.
3. It chooses one version in this order: a live hub before a legacy one, then the latest GenBank release date, then a version with a RefSeq accession, then a version in the revision history of the publication accession.
4. The reference accession is the RefSeq accession of that version if UCSC serves it as a live hub, and the GenBank accession otherwise. The record keeps every accession of the version that UCSC serves.
5. If no candidate is in GenArk, the builder takes a native database that matches. If there is none, the assembly has no UCSC reference.

If a list cannot be fetched, the builder uses the copy in the cache, and the page shows the date written in the GenArk list. Without a copy the build stops.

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

## Ported runs and superseded versions

NCBI sometimes gives an assembly a new version in which every nuclear sequence record is unchanged. The RepeatModeler2 2.0.8 files name sequences by INSDC accession only, so the files of the earlier version are valid for the new one. The depositors do not run the tools again. They copy the three files (`fasta/<accession>-families.fa`, `stk/<accession>-families.stk`, `RepeatMasker/<accession>.fa.out`) on GenomeArk to names that carry the new accession. We call this a ported run.

After a port, the file name gives the new accession and the tools ran on the earlier one. The depositors record the earlier one in a manifest:

`downstream_analyses/repeats/systematic_annotations/RepeatModeler-v2.0.8/ported_runs.tsv`

The manifest is a UTF-8 TSV with one header line and one row per ported assembly. Lines that start with `#` are comments, and the readers ignore columns they do not know.

| Column | Content |
|---|---|
| `assembly_id` | Assembly ID of the freeze table |
| `accession` | The accession in the names of the three files |
| `run_accession` | The accession RepeatModeler2 and RepeatMasker ran on |
| `basis` | `identical_nuclear_records`, or `organelle_only` when the nuclear records are identical and organelle records differ |
| `evidence_date`, `ported_on` | Two dates. The builder copies them to `tracker_data.json` and makes no other use of them |

On 8 December 2026 the manifest held one row: bAcaChl1, `GCA_016904835.3` from `GCA_016904835.2`. A build of that day reported the RM2 .out and the RM2 library named `GCA_016904835.3` as run on `GCA_016904835.2`, with the relation `ported`. They were equivalent under the publication table, Clement's table and UCSC, and partial under Shujun's table and the most used version. The files named `GCA_016904835.2` were still on GenomeArk, so bAcaChl1 had two RM2 deposits on that day. The same build with no manifest reported the new files as run on `GCA_016904835.3`, direct under the publication table. No file was under `superseded_assembly_versions/`.

The builder reads the manifest at each build. `--ported-runs` takes another URL or a local file. For an RM2 library or RM2 .out whose file name carries an `accession` of the manifest:

- `run_on` in the tables, and "Run on" in the detail panel, give `run_accession`.
- `relation` is `ported`.
- The builder compares `run_accession` with the reference accession, as for any other deposit. Under the reference that names the new accession the status is equivalent and the file is usable. A ported file never gets the status direct, also under a reference that names `run_accession` itself: there it is equivalent.
- The note starts with the two accessions, the basis and the name of the manifest.
- `version_mismatches.tsv` and the mismatch tab leave out a ported run whose `run_accession` is the reference accession.

The builder does not take the `basis` column on trust. It compares the NCBI sequence records of the two accessions of each row that names a deposit. If the nuclear records differ, or NCBI returns no records, it writes a warning in the build log and in the note of the deposit. The status depends on the NCBI records only.

When the manifest does not exist (HTTP 403 or 404), the builder writes that in its log and treats no run as ported. Any other error while reading it stops the build, because a build without the manifest would report every ported file as run on the accession in its name. A row is skipped, with a line in the log, when one of its two accessions has no version, when the two are the same, or when the `accession` already has a row.

When the nuclear sequences do change in the new version, the depositors move the earlier run to `RepeatModeler-v2.0.8/superseded_assembly_versions/{fasta,stk,RepeatMasker}/` and run the tools again. The builder counts no file under a directory named `superseded_assembly_versions` as a deposit. The product patterns of `tracker_products.tsv` already fail to match these paths, and `classify_keys()` also skips them before it tries the patterns. The build log and the Definitions tab give the number of such files. The page does not list them. After the move, the change log shows the earlier file as removed.

`scripts/fetch_production_inputs.py` reads the same manifest with its own copy of the reader (`--ported-runs`). When the build accession is an `accession` of the manifest, the `rm2` row of `runs.tsv` gets `run_accession` in the column of that name and a `same_sequences` statement that cites the manifest. The script writes the statement only when every sequence name of the converted BED is a sequence of the build assembly. Otherwise it leaves RM2 out of the run table. A product named by ToLID (NGSEP) follows another rule: the script drops the rows on sequences that are not in the assembly and uses the file when every chromosome has a row ([LTRDENOVO.md](LTRDENOVO.md)). `vgptrack build` accepts a row whose `run_accession` is not the build assembly only with that statement.

## Tables copied from spreadsheets

The scheduled build cannot read Google Sheets, so two references come from committed copies. Each copy starts with two comment lines that give the source and the day of the export; the page shows that day.

`tracker/update_publication_table.py export.csv [date]` writes `tracker/publication_table.tsv` from a CSV export of the spreadsheet tab. It pairs each row with an assembly of the freeze table by accession number (the v2 column, then the earlier accession column), then by scientific name. It does not pair by assembly ID, because the two tables spell 36 of them differently (for example `mEptNil1.1` and `mEptNil1`). The script stops if a freeze assembly pairs with no row. A row that pairs with no freeze assembly keeps its own assembly ID and gets `publication_only` in `species_set`.

`tracker/update_shujun_table.py export.csv [date]` writes `tracker/shujun_table.tsv`. It keeps the rows that have a `GenBank_ID` and pairs each with a freeze assembly: by accession (one of its three accessions is in the revision history of the freeze-table accession, or is the publication accession), then by NCBI taxon ID, then by the species name that NCBI gives the accession. On 7 December 2026, 574 rows paired by accession, 3 by taxon ID and 2 by species name (mEleMax1, fSalAlp3). Two rows paired with no freeze assembly (a dog and a wolf that the sheet marks as removed), and two rows have no `GenBank_ID` (mouse GRCm39, human GRCh38). The file keeps `genbank_id`, `refseq_id`, `cactus_577_acc`, how the row was paired, and the note of the sheet.

- The reference accession of Shujun's table is `genbank_id`. The page shows `refseq_id` beside it. The tracker decides whether the two are one version with its own comparison and does not read the `Similarity` column of the sheet.
- `cactus_577_acc` is not a reference. The detail panel and the References tab show it with its status against the selected reference. It is empty for 6 assemblies.

A deposit counts as another version of a reference accession when its accession is in the NCBI revision history of that reference accession, and as another assembly otherwise. Version 7 applies this rule to every reference. Before, the freeze-table and most-used references used the revision history of the freeze-table accession. This changes the `relation` column in 14 rows of `deposition_status.tsv` and 5 rows of `version_mismatches.tsv` under `most_used` (bPatFas1, fDanRer6, fSalAlp3, kPetMar2, rAnnSte1), from `other_version` to `other_assembly`. No status changes, and the rows under `freeze_table` are the same as before.

## References tab

The tab has five parts.

- The references, with their source, the date of the copy or list, and the number of assemblies that have an accession.
- The number of assemblies by number of distinct versions across the five references.
- Each reference, and the Cactus accession, compared with the selected reference: same accession, equivalent, near equivalent, partial, not comparable. The statuses are those of "Definition of usable", applied to the two accessions.
- The number of assemblies with a usable deposit, per product and per reference.
- The assemblies where the references do not all name the same version, with the accession of each reference and a version label (`v1`, `v2`; equal labels mean one version). The list can be filtered by lineage and by reference.

`reference_accessions.tsv` holds the same data, one row per assembly: for each reference its accession, its GenBank/RefSeq twin at NCBI, whether the twin is the same version, and its version label; the number of distinct versions; each reference compared with each other one (`<a>_compared_with_<b>` is the status of the accession of `a` against the accession of `b`); the RefSeq accession that Shujun's table gives; the UCSC state (`live`, `legacy`, `native`, `none`), the accessions of the chosen version that UCSC serves, and the number of live versions on UCSC; the Cactus accession and its status against each reference.

`reference_versions.tsv` keeps its twelve columns in place. After them come `species_set`, then for the publication table, Shujun's table and UCSC the accession, its status against the freeze-table accession and the number of usable annotations, then the number of distinct versions.

### Snapshot, five references (7 December 2026)

GenomeArk snapshot of 2026-12-07T21:06:03Z, GenArk list dated 6 December 2026. All figures are for the 579 freeze assemblies.

Each reference against the publication table:

| Reference | same accession | equivalent | near equivalent | partial | not comparable |
|---|---|---|---|---|---|
| Shujun's table | 500 | 5 | 10 | 15 | 49 |
| Clement's table | 534 | 2 | 8 | 10 | 25 |
| Most used version | 495 | 2 | 13 | 18 | 51 |
| Served by UCSC | 181 | 394 | 0 | 1 | 3 |

Assemblies with a usable deposit:

| Product | Publication | Shujun | Clement | Most used | UCSC |
|---|---|---|---|---|---|
| RM2 2.0.8 .out | 445 | 459 | 482 | 455 | 446 |
| EDTA gff3 | 480 | 541 | 513 | 534 | 481 |
| Pantera .out | 434 | 491 | 468 | 499 | 437 |
| FasTAN bed | 437 | 495 | 472 | 503 | 440 |
| NGSEP gff | 282 | 301 | 290 | 301 | 283 |
| FastLTR .out | 16 | 17 | 17 | 18 | 16 |
| RM2 + EDTA + Pantera | 360 | 391 | 391 | 391 | 361 |
| ... + FasTAN + NGSEP | 198 | 213 | 213 | 213 | 199 |

- The five references name one version for 495 assemblies, two for 80 and three for 4 (mMyoMys1, bLarFus1, bLarMic1, fDanRer6).
- UCSC serves 578 of the 579 as a live GenArk hub and human as the native database `hs1`. The reference accession is a RefSeq accession for 396. 81 assemblies have more than one live version on UCSC.
- The UCSC reference is the publication accession or an equivalent one for 575 assemblies. The four others are bAquChr1 (the RefSeq twin shares 90.4% of the nuclear bp of the GenBank accession), bPatFas1 (UCSC serves both haplotypes and the builder takes the one released last), mSunEtr1 and mDasMac1 (the publication accession is not on UCSC).
- These figures are the ones Claude Science computed from the snapshot of 2 December, except the UCSC accession of two assemblies (mMyoDau2, bAcaChl1). The GenArk list read here is four days newer; we did not compare the two lists.
- Both publication-only species are live on UCSC: fXipGla1 as `GCF_016859285.1`, the twin of its publication accession with the same nuclear records, and fPlaTei1 as `GCA_061099485.1`.

### Snapshot, publication table (4 December 2026)

- 534 of the 579 freeze assemblies have the same accession in both tables. 23 have the same accession number with a newer version, and 22 have another accession. Of these 22, 17 are `GCA_9900…` assemblies named `…ont.hap1.1` and released on 26 October 2026 (16 birds and sRajBra1).
- Two species are in the publication table only: fXipGla1 (`GCA_016859285.1`) and fPlaTei1 (`GCA_061099485.1`). No tool has a deposit for either. Since version 7 they are rows of the page (see "Rows").
- All 581 publication accessions are current at NCBI and are the latest GenBank version of their revision history.

Usable genome annotations (of 579 assemblies):

| | Freeze table | Publication table |
|---|---|---|
| RM2 2.0.8 .out | 482 | 445 |
| EDTA gff3 | 513 | 480 |
| Pantera .out | 468 | 434 |
| FasTAN bed | 472 | 437 |
| NGSEP gff | 290 | 282 |
| FastLTR .out | 17 | 16 |
| RM2 + EDTA + Pantera | 391 | 360 |
| ... + FasTAN + NGSEP | 213 | 198 |

- The 534 assemblies with the same accession have the same statuses under both references.
- Among the 45 others, no product is usable with the publication table that is not usable with the freeze table.
- For the 22 assemblies with another accession, the freeze-table assembly shares no nuclear sequence record with the publication assembly. Their only usable deposits are the EDTA gff3 files of bAgePho2 and fMelZug1, which are on the publication accession.
- The 23 newer versions, compared with the freeze-table version of the same accession: 2 hold every nuclear sequence record of the newer version (mSacBil1, bAcaChl1), 8 are near equivalent, 10 are partial and 3 share no record (mEptNil1, mDasMac1, rSteOdo2). The comparison is by sequence accession and version, not by sequence content.

## Re-run lists by tool

The "Re-run lists by tool" tab gives, for one tool, the assemblies on which the tool has to be run again and the accession to run it on. That target is the reference accession chosen with the switch, so the list changes with the reference. Without a reference the tab shows no list, and an assembly that has no accession in the chosen reference is left out.

The list uses the genome annotation of the tool where one is deposited for the assembly, and its library otherwise. Legacy runs are left out. The status of that deposit gives the action:

| Action | When |
|---|---|
| none | status direct or equivalent (usable) |
| rerun | status near equivalent, partial or not comparable: the deposit is on another version or assembly |
| check | status incomplete (ToLID-named file lacking chromosomes of the reference), unverified or unknown |
| run | the tool has no current deposit for the assembly |

The tab has a summary table with one row per tool (usable, re-run, check coverage, no deposit), a tool selector, an action filter, a search box and two downloads: the list as TSV, and the target accessions as plain text.

`rerun_lists.tsv` holds the same rows for every tool and each of the five references. Assemblies whose action is "none" are not written. Its columns are `reference`, `tool`, `tool_label`, `assembly_id`, `lineage`, `scientific_name`, `english_name`, `genome_size_bp`, `target_accession`, `ran_on`, `status`, `action`, `judged_product`, `deposited_products`, `note`, `url` and `species_set`.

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

`python build_tracker.py --out out --cache cache --previous <last>/snapshot_listing.tsv` writes `index.html`, the TSV tables, `tracker_data.json` and a new `snapshot_listing.tsv`. With a warm cache the build takes 10 to 60 s here. A first build takes about 20 minutes, most of it NCBI requests (rate limited to 4 per second) and the full read of the 440 NGSEP gff files (4.4 GB). Assembly records are refreshed weekly; sequence records and file checks are reused until the accession or the file changes.

A new tool or product is one new row in `tracker_products.tsv`.

## Limits

- The page was checked with jsdom (41 checks, including agreement of the page counts with the TSV tables under the five references and in the view without a reference, agreement of the References tab with `reference_accessions.tsv`, agreement of the re-run lists with `rerun_lists.tsv`, the separate block of the publication-only species, and rendering from a non-bucket origin). Three checks on ported runs were added on 8 December 2026 and ran only against a four-species test page. We did not run the page checks against a full build after this change. It was also viewed in one browser (Chromium) at desktop and phone widths; other browsers were not tried. The re-run tab, the References tab and the publication-only block were viewed at desktop width only.
- The page file grew from 6.1 MB to 9.4 MB with five references, because the builder stores the status of every deposit once per distinct reference accession.
- The UCSC reference depends on which accessions the other four references give, since the candidates come from their revision histories.
- The view without a reference still depends on the freeze table to decide which accessions belong to one assembly.
- A deposit is detected by file name. An empty or truncated file counts as deposited.
- The content check of accession-named files reads 128 kb per file; it cannot show that every sequence in a file belongs to the stated assembly.
- "Unchanged" rests on INSDC accession.version identity; no sequence was downloaded or compared.
- Tool versions come from directory names.
- One NGSEP run (mCanLor1) matches no freeze assembly and is listed separately.

## Open points

1. Which reference becomes the working definition of the freeze. For the 44 assemblies where the freeze table and the most used version differ, the tools are split between versions: a complete set needs RM2 2.0.8 on the most used version, or the other tools on the table version.
2. NGSEP incomplete files: whether a tolerance should apply (for example usable when at least 99% of chromosome bp is covered), or whether the NGSEP depositors can confirm that every sequence was run.
3. The 23 superseded freeze accessions: move the freeze list to the newer versions, or re-run the tools on the freeze versions.
4. How the two tables copied from spreadsheets are refreshed. Someone has to export each sheet and run its update script; the scheduled build does not see a change of the sheet.
