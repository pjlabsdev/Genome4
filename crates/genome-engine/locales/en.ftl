yes = yes
no = no

### Files and names

input-nothing = No files selected.
input-unknown = This file type is not supported. Use FASTQ, BAM or CRAM.
input-mate-missing = The second FASTQ file of the pair was not found. Select both files.
input-too-many = Select one sample at a time: two FASTQ files, one BAM or one CRAM.
input-not-a-pair = These two FASTQ files do not look like a pair. The names should differ only in 1 and 2.
input-missing = The file no longer exists.
input-kind-fastq = Raw reads (FASTQ)
input-kind-bam = Aligned reads (BAM)
input-kind-cram = Aligned reads (CRAM)
name-empty = Enter a name.
name-characters = Use letters without accents, digits, dot, hyphen and underscore only. The first character is a letter, a digit or an underscore.
name-too-long = The name can have at most 64 characters.
name-reserved = Windows reserves this name. Choose another one.
name-exists = A sample with this name already exists.

### Start

new-sample = New sample
samples = Samples
no-samples = No samples yet.
folder-missing = This folder is not there at the moment: { $path }. If it is on an external drive, connect the drive.
folder-forget = Remove from the list
settings = Settings
open-folder = Open sample folder
local-only = Everything is computed on this computer.
welcome-title = Start with a sample
welcome-text = Genome 4 aligns your reads, looks for variants and types the genes in which that is hard. Your files stay where they are.
settings-broken = The settings could not be read, so the defaults apply. The old file is kept as settings.broken.json. { $error }
drop-title = Drop your files here
drop-text = Two FASTQ files, one BAM or one CRAM
drop-now = Drop to add
choose-files = Choose files
dismiss = Dismiss
program-missing = The analysis program genome was not found. Without it you can read results, but not start an analysis.
choose-program = Choose the program genome
folder-no-sample = There is no sample in { $path }.
sample-gone = This sample's folder is no longer there.

### State of a sample

status-new = Not analyzed yet
status-starting = Starting
status-running = { $done } of { $all } steps done
status-done = Finished
status-skipped = Finished, { $n } skipped
status-partial = Finished with errors
status-failed = Failed
status-cancelled = Stopped
status-interrupted = Interrupted
status-unreadable = Files cannot be read
state-waiting = waiting
state-running = running
state-done = done
state-failed = failed
state-skipped = skipped
state-cancelled = stopped
state-unknown = unknown state

### New sample

change = Change
sample-name = Name of the sample
name-hint = The name becomes the folder name.
analyses = Analyses
analyses-text = Everything that is ready is selected.
tools-asking = Checking which analyses are ready
tools-unknown = The list of analyses could not be read. All available analyses will run.
tool-no-program = Not ready. The program { $name } was not found.
tool-missing = Not ready. Missing: { $what }
tool-missing-size = Not ready. Missing: { $what } ({ $size })
reference = Reference genome
reference-none = Default of the program
reference-text = Only needed if you want to use your own file instead of the default.
reference-cram = Choose the file this CRAM was made with. Without it, some analyses may not be possible.
choose-reference = Choose reference
remove = Remove
disk-free = { $free } free in { $path }. Roughly { $need } are needed.
disk-low = Only { $free } are free in { $path }. Roughly { $need } are needed. You can choose another folder in the settings.
create-start = Create and start
create-only = Create only

### Sample

tab-findings = Findings
tab-analysis = Analysis
tab-log = Log
start = Start analysis
continue = Continue analysis
stop = Stop analysis
stop-hint = Finished steps are kept. You can continue later.
stopping = Stopping
open-report = Open report
show-folder = Show folder
not-started = The analysis has not been started yet.
start-no-input = The input files of this sample are not known. Create a new sample with the files.
file-gone = This file is missing: { $path }
start-failed = The analysis could not be started: { $error }
sample-unreadable = Some files of this sample cannot be read:
interrupted-text = The last analysis ended without finishing, for example because of a crash or a power failure. Continue the analysis: finished steps are kept.
ended-early = The program ended with an error. Its last lines:
ended-silent = No output, exit code { $code }
progress = Progress
elapsed = Running for { $time }.
step-left = About { $time } left for this step.
can-close = You can close this window. The analysis keeps running.
view-result = View result
error-cause = Cause
error-action = What to do
error-code = Code
input = Input files
folder = Folder

### Log

log-search = Search the log
log-all = Everything
log-info = Messages
log-warn = Warnings
log-error = Errors
log-empty = There is no log yet.
log-count = { $n ->
    [one] { $n } line. Times are in UTC.
   *[other] { $n } lines. Times are in UTC.
}
log-dropped = { $n ->
    [one] { $n } earlier line is only in the file run.log.jsonl.
   *[other] { $n } earlier lines are only in the file run.log.jsonl.
}
log-broken = { $n ->
    [one] { $n } line could not be read.
   *[other] { $n } lines could not be read.
}

### Findings

all-findings = All findings
findings = Findings
findings-soon = Findings appear here as soon as the first analysis is done.
findings-none = There are no findings yet.
findings-without = Not examined, so nothing is listed here for: { $names }.
findings-why = Show the reasons
findings-more = The analysis is still running. More findings will follow.
full-result = Full result
more-findings = { $n ->
    [one] { $n } more finding in the full result.
   *[other] { $n } more findings in the full result.
}
no-findings = This analysis reports no findings.
report-unreadable = This result cannot be read:
other-sample = This result belongs to the sample { $found }, not to { $expected }.
checksum-wrong = This result was changed after it was written or is damaged. Do not rely on it.
quality-low = The data does not meet every quality requirement of this analysis. See Quality.
certain = Certain
partial = Partly certain
uncertain = Uncertain
unstated = No statement on certainty
source = Source: { $file }, { $path }
source-file = Source: { $file }
open-page = Open as web page
meaning = Meaning
quality = Quality
quality-measure = Measure
value = Value
requirement = Requirement
verdict = Result
met = met
not-met = not met
method = Method
validation = Validation
limits = Limits
limit-sample = In this sample: { $text }
literature = References
block-unknown = This version of the app cannot draw this part ({ $kind }). The web page shows it.
table-empty = No entries.
ruo = For research use only. Not a medical device and no substitute for medical advice.

### Settings

language = Language
as-system = Same as system
appearance = Appearance
text-size = Text size
brightness = Brightness
folders = Folders and program
about = About Genome 4
light = Light
dark = Dark
choose = Choose
use-default = Use default
samples-folder = Folder for new samples
data-folder = Reference data
data-folder-none = Default of the program
program = Analysis program
program-none = Not found
threads = Processor cores
threads-all = Use all { $n }
threads-used = cores
version = Version
license = Licenses
license-text = Fonts: Fira Sans and Fira Code, SIL Open Font License 1.1. Layout and icons come from Mindfrei by PJ Labs (MIT or Apache 2.0).

### Map

tab-map = Map
on-map = Show { $gene } on the map
map-search = Gene or position
map-not-found = Nothing found. Try APOE, chr19:44.9M or 6p21.3.
map-whole = All chromosomes
zoom-in = Zoom in
zoom-out = Zoom out
map-strip = Position on { $name }
map-spoken = Map of { $region }. Arrow keys move, plus and minus zoom.
map-hint = Drag to move, use the wheel to scroll, and Ctrl or Cmd with the wheel to zoom. After a click, arrow keys, plus and minus work too.
map-hint-all = Rings mark findings: full means certain, half partly certain, dashed uncertain. Click a chromosome or a ring.
map-assembly = The map exists only for GRCh38. This sample uses { $assembly }.
map-no-bam = There are no aligned reads yet.
map-no-index = The BAM has no index (.bai). The map shows genes and findings, but no reads.
map-other = The BAM is not aligned to GRCh38. The map shows no reads, because they would be in the wrong place.
map-read-error = The BAM cannot be read: { $error }
map-loading = Loading
map-amount = Amount of data from the index (not coverage)
map-depth = Coverage, up to { $max }
map-zoom-depth = Zoom in to 500,000 bases or less to see coverage.
map-zoom-reads = Zoom in to 60,000 bases or less to see single reads.
map-no-md = The reads carry no MD field, so differences from the reference are unknown.
map-no-reads = No reads here.
map-hidden = { $n ->
    [one] { $n } read is not drawn.
   *[other] { $n } reads are not drawn.
}
read-tip = { $start } to { $end }, mapping quality { $mapq }
read-forward = Forward strand
read-reverse = Reverse strand
read-duplicate = Duplicate
read-secondary = Secondary or supplementary alignment
read-phase = Phase { $n }

### Search

cmd-open = Search
cmd-everything = Search everything
cmd-hint = Gene, position, finding, sample or action
cmd-none = Nothing found.
cmd-gene = Gene
cmd-place = Position
cmd-finding = Finding
cmd-sample = Sample
cmd-action = Action

### Ribbon and window

ribbon-file = File
ribbon-home = Home
ribbon-view = View
ribbon-help = Help
group-sample = Sample
group-analysis = Analysis
group-tools = Tools
group-certainty = Certainty
group-go = Go to
group-width = Width of the section
group-zoom = Zoom
group-show = Show
ribbon-new = New|sample
ribbon-open = Open|folder
ribbon-start = Start|analysis
ribbon-continue = Continue|analysis
ribbon-report = Open|report
ribbon-all = All|findings
ribbon-page = As web|page
ribbon-zoom-in = Zoom in
ribbon-zoom-out = Zoom out
ribbon-dark = Dark|mode
ribbon-keys = Keyboard|shortcuts
ribbon-close = Collapse ribbon
ribbon-open-again = Expand ribbon
dark-mode = Dark mode
keys = Keyboard shortcuts
quit = Quit
next-sample = Next sample
previous-sample = Previous sample
add-sample = Add sample
now-running = Analysis running, { $n } %
ready = Ready
window-minimize = Minimize
window-maximize = Maximize
window-restore = Restore
window-close = Close
span-chromosome = Whole chromosome
span-chromosome-hint = Shows the whole chromosome.
span-genes = Genes (1 Mb)
span-genes-hint = Shows one million bases around the center.
span-reads = Reads (50 kb)
span-reads-hint = Shows 50,000 bases around the center, with single reads.
span-bases = Bases (100 bp)
span-bases-hint = Shows 100 bases around the center, with letters.
map-back = Previous section
map-genome = GRCh38, all chromosomes
open-report-hint = The overall report opens in your browser.
open-folder-hint = Opens a sample whose folder already exists.

### Why something is not possible right now

no-sample-open = No sample is open.
gate-running = The analysis is already running.
gate-other-runs = Another sample is being analysed. Start this one when that analysis is finished: two at once would run out of memory.
gate-not-running = No analysis is running.
gate-complete = All steps are done.
gate-no-report = The overall report is available once the analysis is finished.
gate-no-tool = First open the result of a tool that has a web page.
gate-map = Open the map first.
gate-region = Choose a chromosome or a position first.
gate-no-way-back = There is no earlier section.
gate-one-sample = There is no other sample.

### File

back = Back
file-open = Open
file-info = Information
file-single = Single tools

### Properties

properties = Properties
properties-hint = Shows details of what is selected on the right.
properties-close = Close properties
nothing-picked = Nothing selected
nothing-picked-text = Click a finding to see its certainty, source and gene.
state = State
assembly = Assembly
duration = Duration
from = From
to = To
copy-place = Copy position
count-findings = { $n ->
    [one] { $n } finding
   *[other] { $n } findings
}
findings-hidden = { $n ->
    [one] { $n } hidden
   *[other] { $n } hidden
}
genes-here = { $n ->
    [one] { $n } gene in the section
   *[other] { $n } genes in the section
}
genes-more = { $n ->
    [one] { $n } more gene
   *[other] { $n } more genes
}

### Reference data

data-text = Genome 4 compares your reads with these files. They are downloaded once, checked and stay on this computer. Your own data is never sent anywhere.
data-open = Get reference data
data-asking = Checking what is there
data-unknown = The state of the reference data could not be read.
data-ready = Everything is there. All analyses can run.
data-load-all = Download what is missing
data-load = Download
data-size = About { $size } on the disk
data-free = Free space
data-loading = Downloading reference data
data-loading-part = Working on: { $part }
data-background = You can keep working. The download continues when you close the app.
data-stop = Stop download
data-state-ready = Ready
data-state-missing = Missing
data-state-partial = Incomplete
data-state-outdated = Outdated
data-state-loading = In progress
data-failed = Not finished: { $part }
data-error-net = The source could not be reached. Check the connection and try again. What has been downloaded is kept.
data-error-space = There is not enough free space. Free some space or choose another folder.
data-error-checksum = A downloaded file was damaged twice. Try again later or on another network.
data-error-program = A program that builds this part is missing. Install the complete package.
data-error-reference = The reference genome is needed first.
data-error-processor = This processor cannot compute the encryption of the download. The handbook describes how to use a file from another computer.
data-ref = Reference genome
data-ref-text = GRCh38. Needed for variants, annotation and target regions.
data-index = Alignment index
data-index-text = Built here from the reference genome. Takes about half an hour and up to 12.3 GB of memory. Only needed for FASTQ files.
data-hla = HLA database
data-hla-text = Known HLA alleles
data-kir = KIR database
data-kir-text = Known KIR alleles
data-anno = Annotation
data-anno-text = Genes, effects and known variants
data-loci = Target regions
data-loci-text = Pharmacogenes, repeats, mitochondrial and Y haplogroups
tab-variants = Variants
variants-reading = Reading variants
variants-reading-text = Only the first time. After that the list opens at once.
variants-no-step = There are no annotated variants for this sample yet. They come from the step Annotation.
variants-no-csq = This file holds no annotation. Run the step Annotation again.
variants-assembly = These variants are not in GRCh38. The list and the map need GRCh38.
variants-search = Gene, rsID or place
variants-pathogenic = ClinVar: pathogenic
variants-high = Strong effect
variants-protein = Changes the protein
variants-all = All with effect or in ClinVar
variants-rare = Rare only (under 1 %)
variants-pathogenic-hint = Listed in ClinVar as pathogenic or likely pathogenic
variants-high-hint = Premature stop, frameshift, lost splice site or similar
variants-rare-hint = At most 1 % in gnomAD, or not listed there
variants-count = { $shown } of { $all } variants with an effect or a ClinVar entry. This sample has { $total } variants in all.
variants-filtered = Rejected by the filter of the variant caller and not listed: { $n }.
variants-unsure = Uncertain: marked so by the variant caller.
variants-weak = Limits without a statement of the variant caller: fewer than { $depth } reads, genotype quality below { $quality }, or the variant in less than { $share } % of the reads.
variants-empty = No variant matches this choice.
variants-col-gene = Gene
variants-col-place = Place
variants-col-change = Change
variant-effect = Effect
variant-consequence = Consequence
variant-protein = Protein
variant-coding = Coding sequence
variant-transcript = Transcript
variant-elsewhere = Stronger effect in another transcript: { $effect } ({ $transcript })
variant-genotype = Genotype
variant-reads = Reads
variant-reads-of = { $alt } of { $all } with this variant
variant-quality = Genotype quality
variant-real = Probability that the variant is real
variant-right = Probability that the genotype is right
variant-unsure = Marked as unsure by the variant caller. Check before any use.
doubt-share = The share of reads with this variant does not fit one of two copies.
doubt-few = Too few reads to rule out a second allele.
doubt-length = Many reads show another length than this genotype.
doubt-near = Directly beside an unsure insertion or deletion.
doubt-overlap = A single-base change under a possible deletion.
doubt-copies = Two alleles where the sample has one copy, or a call where it has none.
doubt-quality = The reads alone give a genotype quality below 20.
doubt-depth = Read depth far above the average of the sample.
doubt-misfit = At least a quarter of the reads show other differences nearby that no variant explains.
doubt-other = Reason given by the variant caller: { $name }.
variant-support = Certainty of the genotype
variant-supported = Well supported by the reads
variant-known = Known about it
variant-frequency = Frequency
variant-no-frequency = Not listed
variant-no-clinvar = Not listed
variant-review = Review status
variant-disease = Condition
variant-clinvar-id = ClinVar ID
variant-clinvar-note = Classification by ClinVar, not by Genome. For research only.
variant-none-picked = Click a variant to see its details here.
zygosity-both = Both copies
zygosity-one = One copy
zygosity-single = Single copy
zygosity-unknown = Unknown
clinvar-pathogenic = Pathogenic
clinvar-likely-pathogenic = Likely pathogenic
clinvar-conflicting = Conflicting
clinvar-uncertain = Uncertain
clinvar-benign = Benign
clinvar-other = Other
effect-transcript-ablation = Gene removed
effect-splice-acceptor = Splice acceptor
effect-splice-donor = Splice donor
effect-stop-gained = Premature stop
effect-frameshift = Frameshift
effect-stop-lost = Stop lost
effect-start-lost = Start lost
effect-inframe-insertion = In-frame insertion
effect-inframe-deletion = In-frame deletion
effect-missense = Amino acid change
effect-protein-altering = Protein change
effect-splice-region = Near splice site
effect-splice-donor-5th-base = Splice donor, 5th base
effect-splice-donor-region = Splice donor region
effect-splice-polypyrimidine-tract = Before splice acceptor
effect-synonymous = Synonymous
effect-stop-retained = Stop retained
effect-start-retained = Start retained
effect-5-prime-utr = 5' UTR
effect-3-prime-utr = 3' UTR
effect-intron = Intron
effect-upstream-gene = Before the gene
effect-downstream-gene = After the gene
effect-intergenic = Between genes
effect-non-coding-transcript-exon = Non-coding exon
variants-of = Variants of { $what }
tab-compare = Compare
compare-with = Compare with { $name }
compare-other = Compare with
compare-choose = Choose a sample
compare-text = Choose a second sample. Its findings and variants then stand next to those of this one.
compare-differences = Only differences
compare-count = Different: { $different }. Only numbers: { $numbers }. The same: { $same }.
compare-numbers = Only the numbers differ
compare-missing = No statement
compare-same = No differences.
compare-nothing = There are no results of both samples yet.
compare-any = All differences
compare-only = Only { $name }
compare-both = In both
compare-variants = { $both } in both, { $a } only in { $first }, { $b } only in { $second }.
compare-caution = Not found can also mean too few reads at this place. The map shows them.
compare-not-found = Not found
compare-versions = The two samples were annotated with different versions of anno-wgs. Run the older one again before you rely on small differences.
compare-family = Family
family-parent = Other parent
family-text = Choose the other parent. { $name } counts as one parent, { $child } as the child. Then each variant shows whom it comes from.
family-all = All
family-neither = In neither parent
family-neither-hint = Can be new in the child. More often the variant was missed in the parents or is an error in the child. Check the reads in the map.
family-from = Only from { $name }
family-both = Both copies affected
family-both-hint = The same variant from both parents, or two different ones in the same gene, one from each parent. Only variants that pass the filter count.
family-conflict = Does not fit inheritance
family-conflict-hint = Both copies in the child, but only one parent has it. Or one copy in the child although both parents have it on both. The cause can be an error or a missing piece. Applies to chromosomes 1 to 22.
family-count = { $shown } variants.
family-stranger = { $share } % of the variants are in neither parent. That is more than expected for a child and its parents. Check whether the samples are right.
table-map = Show on the map
map-variants = Variants with an effect or an entry in ClinVar
map-variants-wide = Variants classified as pathogenic in ClinVar. Zoom in to see all.
map-variants-more = More right beside it: { $n }

moment = { $year }-{ $month }-{ $day }, { $time } UTC
history-state = Results of { $time }
history-now = Now
history-before = Before
history-version = { $name }: { $from } before, { $to } now.
history-build = { $name }: same version, new build ({ $from } before, { $to } now).
history-input = Same program and data. The input or a setting was different.
history-new = New
history-gone = No longer found
history-unchanged = Unchanged
history-no-clinvar = Not listed in ClinVar
history-no-variants = No earlier variants to compare. Either the annotation has not been repeated since then, or only the list of a later run was kept.
history-variants = { $changed } changed, { $a } new, { $b } no longer found, { $listed } in ClinVar only before or only now, { $both } in both.
history-news = { $n ->
    [one] One finding is different from the run before.
   *[other] { $n } findings are different from the run before.
}
history-show = Show changes
evidence-values = Measured values
evidence-source = As { $tool } wrote them to { $file }, { $path }.
evidence-entries = { $n ->
    [one] one entry
   *[other] { $n } entries
}
evidence-yes = Yes
evidence-no = No
evidence-reads = Show the reads at { $place }
evidence-origin = Origin
evidence-program = Program
evidence-finished = Finished
evidence-paper = Method and paper
evidence-no-validation = The report of this tool states no validation.
net-offline = Local, offline
net-loading = Loading reference data
net-hint = Everything is computed on this computer. Only reference data is loaded from the internet, and only when you ask for it.
scroll-hint = Page up, page down, Home and End scroll. Tab moves between controls, Space or Enter presses them.

### Arbeitsablauf

tab-report = Report
next-step = Next: { $name }
show-on-map = Show on the map
gate-no-place = Choose a variant or a finding with a gene first.
group-needs = Needed once
group-deeper = Look closer
group-filter = Filter
group-content = Content
ribbon-stop = Stop|analysis
ribbon-steps = Steps
ribbon-data = Reference|data
ribbon-on-map = On the|map
ribbon-folder = Show|folder
variants-now = Shown: { $what }
compare-none = There is nothing to compare with yet. This needs a second sample, or an earlier result of this one after a new run.
report-check = Check before you pass it on
report-show = Show
report-overall = Overall report
data-back = Continue with the new sample
ribbon-whole = Whole|genome
ribbon-section = Previous|section
