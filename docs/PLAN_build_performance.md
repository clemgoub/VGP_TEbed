# Plan: build time and memory

Status: plan only, nothing implemented. Written 2026-11-22 after the summary
lanes work (`docs/PLAN_summary_lanes.md`). Two directions: make the software
cheaper, and run it well on a cluster. The software work comes first, because
it lowers the memory and time a cluster job has to request.

## 1. What a build costs today

Black goby, `GCA_951799975.1`: 869 Mb assembly, 10 tools, 11,102,565 hits.
One process on a 10-core laptop.

Full build of 2026-11-19 (`work-lanes.build.log`): 2,214 s wall, 18.7 GB peak
resident memory.

| Stage | Seconds | Share |
|---|---|---|
| ingest (read 10 BED16 files, harmonise, self-overlap) | about 60 | 3 % |
| all-tool segmentation and parquet | 111 | 5 % |
| lane `combined` (segment, coalesce, merge, two bigBeds) | 836 | 38 % |
| lane `te` | 689 | 31 % |
| lane `tandem` | 67 | 3 % |
| signals (3 bigWig, 1 bigBed) | 140 | 6 % |
| per-tool tracks (10 bigBeds, 11.1 M rows) | 197 | 9 % |
| `toolUnique` | 110 | 5 % |

The lanes are 72 % of the build. The ingest figure is the total minus the
logged stages; the others are differences between log timestamps.

Where the lane time goes, measured on the largest sequence (`OX637595.1`,
76.5 Mb, 8.8 % of the assembly, combined lane;
`work-lanes/staging/profile.log`):

| Step | Seconds |
|---|---|
| `segment_all` | 4.3 |
| `add_eligibility` | 0.2 |
| `coalesce_by_mask` | 5.4 |
| `build_segment_bed` | 3.5 |
| `merge_for_display` | 71.6 |
| `core_runs` | 0.2 |
| `build_summary_bed` | 6.2 |
| write two BED text files | 3.3 |

`merge_for_display` and `build_summary_bed` ran under cProfile, which slows
Python-level loops, so 71.6 s overstates the merge. A second measurement ran
without the profiler: rebuilding only the three segment tracks from saved
lane segmentations took 336 s, and rebuilding segment and element tracks took
1,244 s, both including ingest. The difference is 908 s.

Inside `merge_for_display`, the profiler attributes the time to pandas
`groupby.apply`: 15 calls making 2.8 million Python function calls on that
one sequence. They are the four bitmask unions written as
`apply(lambda s: np.bitwise_or.reduce(...))` and the per-tool and
per-element `idxmax` calls.

Memory:

* The hits table is 8.9 GB in memory (25 columns, most of them Python
  strings). Peak after ingest alone is 7.1 GB.
* The table stays alive until the per-tool tracks are written, near the end
  of the build.
* `segment_sequence` allocates one int32 row per tool bit per base for the
  class ids: 10 rows x 76.5 Mb x 4 bytes = 3.1 GB for the largest goby
  sequence. This term grows with the longest sequence, so a 250 Mb mammalian
  chromosome would need about 10 GB for it alone. That figure is arithmetic,
  not a measurement.
* Not measured: which stage of the full build reaches the 18.7 GB peak.

## 2. Software

Each step must leave the outputs identical. S0 adds the test that checks it.

**S0. Save reference outputs before touching the code.** Save the BED tables of all
six lane tracks, `toolUnique` and the signals for the bundled test slice and
for one goby chromosome. Add a test that compares a fresh build to them
byte for byte. Every later step must pass it.

**S1. Vectorise the group reductions in `merge_for_display`.** Segments are
sorted and element ids are contiguous, so every per-element reduction can be
`np.<ufunc>.reduceat` over the element start indices, as
`coalesce_by_mask` and `_element_conflict` already do. Replace the four
`apply(lambda ...)` unions and the `idxmax` calls. I expect this to remove
most of the element time, which is the largest single cost in the build, but
I have not prototyped it.

**S2. Vectorise the row loops in `build_summary_bed`.** It builds
`perToolClass`, `flags` and `mouseOver` with Python loops over every element
(2.2 M in the combined lane). `build_segment_bed` does the same job with
array operations and takes 3.5 s where this takes 6.2 s on fewer rows
(genome-wide, 2.2 M elements against 5.4 M segments).

**S3. Shrink the hits table.** Store `chrom`, `tool_id`, the class labels
and `canonical_path` as categoricals, coordinates as int32, and the
RepeatMasker numeric fields as float32. Write the per-tool tracks right
after ingest, then drop the columns only they use. Measure the peak again
after this step; I expect it to fall by several GB.

**S4. Shrink the per-base class array.** Allocate rows only for the tools
present on the sequence, and use int16 if the class registry has fewer than
32,768 paths (check and fall back to int32 otherwise).

**S5. Work one sequence at a time, in parallel.** No segment or element
crosses a sequence boundary, so segmentation and both track designs can run
per sequence and be concatenated. Add `--threads N` with a process pool over
sequences, largest first. Memory per worker is then set by the longest
sequence (S4), not by the genome. The three lanes can also run as separate
processes; per-sequence parallelism is the more general of the two.

**S6. Stop sorting twice and convert in parallel.** The BED tables are
sorted in pandas and then again by `bedSort` inside `bed_to_bigbed`. Pass
`sort=False` where the table is already sorted. The 21 bigBed and bigWig
conversions are independent single-threaded processes and can run together.

**S7. Make "rebuild the tracks" a command.** A change to a display rule
(colour, merge rule, hover text) does not change ingest or segmentation. The
ad-hoc script `work-lanes/staging/rebuild_tracks.py` rebuilt the six lane
tracks from `segments_<lane>.parquet` in 1,244 s. Turn it into
`vgptrack tracks --from work/`, save the registry and the hits needed for it
next to the parquet files so that it no longer re-reads the inputs, and have
`build` skip stages whose outputs are newer than their inputs.

**S8. Log time and peak memory per stage.** The build log has them per lane
only. A cluster request is sized from per-stage figures.

Order: S0, S1, S8, then measure again. That measurement sets how soon S2 to
S7 are worth doing. Among them, S2 to S4 come first, then S5, then S6 and S7.

## 3. Cluster runs

Assumptions to confirm: the cluster uses SLURM, compute nodes have local
scratch, and outbound HTTPS is allowed from where uploads would run. I have
no record of the partitions, account or paths you use, so this section names
none.

**H1. One job per assembly, as a job array.** Assemblies share nothing, so
each accession is one array task. The task reads its row from a table of
accession, chrom.sizes, alias file and one BED per tool.

**H2. Size the request from measurements.** Today a goby-sized job needs one
core, about 20 GB and 40 minutes. I expect a smaller request after S1 to
S4. Set it from the per-stage log of S8 on three assemblies of different
sizes, with a margin, and record `MaxRSS` and elapsed time from `sacct` for
every task so the next round of requests is based on data. From section 1 I
expect memory to scale with the number of hits and with the longest
sequence; the three assemblies will show whether it does.

**H3. Use cores inside one job.** With S5, request
`--cpus-per-task N` on one node and pass `--threads N`. Memory then has to
cover N workers each holding one large sequence. A scatter-gather of
separate jobs per chromosome is possible. For a genome that builds in under
an hour I expect the queue wait to cost more than the split saves, but I
have no queue times for your cluster. Keep the split for genomes where one
sequence does not fit a node's memory.

**H4. Intermediates on node-local scratch.** A goby build writes 9 GB of
intermediates and a 2.2 GB hub. Run with `--work` on local scratch, copy the
hub directory to shared storage at the end, and keep
`segments*.parquet` only if S7's fast rebuild is wanted.

**H5. A pinned environment.** The pipeline needs pandas, numpy, pyarrow and
the UCSC utilities for the node's platform. Pin versions in a lock file or a
container image. The `np.char.add` failure fixed in commit `2e6fada`
appeared when the code first ran in a fresh environment with numpy 1.26.
`bigfiles.fetch_kent_tools` can fetch the Linux
binaries once into a shared directory.

**H6. Hosting capacity.** hubSpace gives 10 GB per
account (stated in `scripts/hubspace_upload.sh`) and the goby hub is 2.2 GB,
so about four goby-sized assemblies fit. More than that needs another host for the
bigBed and bigWig files, with `hub.txt` pointing at it. This needs a
decision before a multi-assembly run. Uploads also need the API key on
whichever machine runs them.

**H7. Run the same checks in the job.** Keep hubCheck and
the lane checks in the job, so a failed check fails the array task, and
collect the per-lane counts from each log into one table across assemblies.

## 4. Open questions

1. Which cluster and scheduler, and what are the partition, account and
   scratch conventions?
2. How many assemblies, and what is the largest genome and the longest
   chromosome among them?
3. Where will the hubs be hosted beyond the first four assemblies?
4. Is byte-identical output (S0) the right requirement, or may hover text
   and field order change during the optimisation?
