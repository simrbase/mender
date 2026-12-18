#!/usr/bin/perl
use strict;
use warnings;
use Getopt::Long;
use File::Basename qw(dirname);
use Cwd qw(abs_path);

## extend_genes.pl
##
## Step 6b of the Mender pipeline ("extend"). Rebuilds gene models that are fragments of a
## bigger gene the annotation did not call in full.
##
## merge_split_genes.pl joins two or more ANNOTATED neighbours that tile one reference protein
## end to end. A gene whose missing part was never annotated -- or whose pieces leave a gap in
## the reference because exons are missing (Congeria CRY1: two models cover residues 204-328
## and 439-502 of a 503-aa Dreissena cryptochrome; miniprot aligns all 503 at 91% identity) --
## is out of its reach. Tested on 50 lone fragment-shaped Congeria genes: 35 had a bigger gene
## in the genome (23 over same-strand annotated neighbours, 12 over unannotated sequence).
##
## Candidates, from step 2's DIAMOND hits (own-species Trinity ORFs, the close relative, more distant
## species): a gene where, for any reference source (id prefix: TRINITY, XP, LOTGI, ...), the best hit
## covers >= --min_qcov % of the gene's protein but < --max_ref_cov % of the reference protein (the
## protein is a piece of something longer). Per source, because the best hit overall is often an ORF of
## the gene's own fragmented transcript, as short as the gene. Genes already merged in step 6 (source Mender)
## and genes merged away (not in the annotation) are left out.
##
## Each candidate is handed to rebuild_with_miniprot.pl as a one-piece merge: its references
## (its hits of that fragment shape, best first, at most --max_refs) are aligned with miniprot to
## the gene +/- --flank bp, and the same SUPPORTED test applies (protein coverage >=
## --min_prot_cov, no frameshift, no in-frame stop, the model overlaps the gene). A SUPPORTED
## model replaces the gene. Every other gene on the same strand whose CDS the new model's CDS
## overlaps is absorbed -- but only if that gene has a DIAMOND hit to the same reference protein
## (a piece of the same gene) or no DIAMOND hit to anything (no sign it is a gene of its own), AND
## the new model contains it: reads >= --min_in_frame (0.5) of its CDS in the same frame and is not
## shorter than it. A model running into any other gene -- one with hits to another reference, or
## one it does not contain (OVERLAPS_OTHER_GENE:<gene>[:longer_than_model|:not_in_frame]) -- is
## rejected, so a real or better neighbouring gene is never swallowed. Genes on the other
## strand are not touched. Candidates are taken in gene-id order; one absorbed by an earlier
## extension is not extended again.
##
## Output: --out (the annotation with extended genes: source Mender, merge_id=extend_<n>,
## merged_from=<gene>[,<absorbed>...], extended_from=, absorbed=), the replaced genes appended to
## --removed_gff (so step 8 restores them when an extension FAILs), --report (one row per
## candidate), and one line per extension appended to --log ("extend_<n> ...", counted by the
## step 6 gene-count check).
##
## IDs: an extended gene is the same gene with a better model, so it keeps its ID with the
## version raised by one (BRAPUM1g000146000.1 -> BRAPUM1g000146000.2; an ID with no version gets
## .2; a version already in the annotation is skipped). Its first transcript's ID is raised the
## same way. Alias= on the gene lists the old ID and every absorbed gene's ID; Alias= on the
## transcript its old ID, so a search by an old ID still finds the gene.
##
## The rebuild uses the same false-join guards as merges: --exclude_ref_desc, --min_species and
## --ref_species are passed to rebuild_with_miniprot.pl (run_mender.pl gives the [miniprot] values),
## and step 8's review_species applies to extended genes too.
##
## Usage:
##   perl extend_genes.pl --annotation merges.gff --diamond diamond.out --ref_fa ref.fa \
##        --genome_fa genome.fa --removed_gff removed.gff --out merges.extended.gff --report extend.tsv \
##        [--log merges.log] [--genes list.txt] [--min_qcov 80] [--max_ref_cov 50] [--flank 50000] [--max_refs 5] \
##        [--min_prot_cov 0.80] [--threads 1] [--scratch DIR] [--miniprot_bin miniprot] \
##        [--samtools_bin samtools] [--perl_bin perl]

my ($annotation, $diamond, $ref_fa, $genome_fa, $removed_gff, $out_gff, $report, $log, $genes_file);
my $min_qcov     = 80;
my $max_ref_cov  = 50;
my $flank        = 50000;
my $max_refs     = 5;
my $min_in_frame = 0.5;
my $min_prot_cov = 0.80;
my $threads      = 1;
my $scratch      = ".";
my $miniprot_bin = "miniprot";
my $samtools_bin = "samtools";
my $perl_bin     = "perl";
# passed to rebuild_with_miniprot.pl unchanged (see its header): the same false-join guards as merges
my $exclude_ref_desc = "readthrough|novel protein";
my $min_species      = 1;
my $ref_species;
GetOptions(
    "annotation=s"   => \$annotation,
    "diamond=s"      => \$diamond,
    "ref_fa=s"       => \$ref_fa,
    "genome_fa=s"    => \$genome_fa,
    "removed_gff=s"  => \$removed_gff,
    "out=s"          => \$out_gff,
    "report=s"       => \$report,
    "log=s"          => \$log,
    "genes=s"        => \$genes_file,
    "min_qcov=f"     => \$min_qcov,
    "max_ref_cov=f"  => \$max_ref_cov,
    "flank=i"        => \$flank,
    "max_refs=i"     => \$max_refs,
    "min_in_frame=f" => \$min_in_frame,
    "min_prot_cov=f" => \$min_prot_cov,
    "threads=i"      => \$threads,
    "scratch=s"      => \$scratch,
    "miniprot_bin=s" => \$miniprot_bin,
    "samtools_bin=s" => \$samtools_bin,
    "perl_bin=s"     => \$perl_bin,
    "exclude_ref_desc=s" => \$exclude_ref_desc,
    "min_species=i"      => \$min_species,
    "ref_species=s"      => \$ref_species,
) or die "Error in options\n";
for my $required ([annotation => $annotation], [diamond => $diamond], [ref_fa => $ref_fa], [genome_fa => $genome_fa],
                  [removed_gff => $removed_gff], [out => $out_gff], [report => $report]) {
    die "--$required->[0] is required\n" unless defined $required->[1];
}
my $rebuild_script = dirname(abs_path($0)) . "/rebuild_with_miniprot.pl";
die "rebuild_with_miniprot.pl not found next to $0\n" unless -e $rebuild_script;

# ---------------------------------------------------------------- the annotation, gene by gene
# @items: ["line", text] for lines outside gene blocks, ["gene", id] for each gene block
my (@items, %gene_block, %gene_line, %gene_source, %gene_strand, %gene_chr, %gene_of_tx, %cds_of_gene, %first_tx_cds, %first_tx);
{
    open my $in, "<", $annotation or die "cant open $annotation: $!\n";
    my $current;
    while (my $line = <$in>) {
        chomp $line;
        my @f = split /\t/, $line;
        if (@f >= 9 && $f[2] eq "gene") {
            my ($gid) = $f[8] =~ /ID=([^;]+)/;
            $current = $gid;
            push @items, ["gene", $gid];
            $gene_line{$gid} = $line;
            $gene_block{$gid} = [];
            ($gene_source{$gid}, $gene_strand{$gid}, $gene_chr{$gid}) = ($f[1], $f[6], $f[0]);
            next;
        }
        if (@f >= 9 && defined $current) {
            push @{ $gene_block{$current} }, $line;
            my ($fid) = $f[8] =~ /ID=([^;]+)/;
            my ($parent) = $f[8] =~ /Parent=([^;]+)/;
            if ($f[2] eq "mRNA" && defined $fid) {
                $gene_of_tx{$fid} = $current;
                $first_tx{$current} //= $fid;
            }
            if ($f[2] eq "CDS") {
                push @{ $cds_of_gene{$current} }, [$f[3], $f[4]];
                push @{ $first_tx_cds{$current} }, [$f[3], $f[4]] if defined $parent && $parent eq ($first_tx{$current} // "");
            }
            next;
        }
        $current = undef unless $line =~ /^#/;
        push @items, ["line", $line];
    }
    close $in;
}

# ---------------------------------------------------------------- step 2's hits
# per protein: its hits, best bitscore first; per gene: every reference it hits (absorb check)
my (%hits_of, %gene_refs);
{
    open my $in, "<", $diamond or die "cant open $diamond: $!\n";
    while (my $line = <$in>) {
        chomp $line;
        # qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore scovhsp slen qcovhsp qlen
        my @f = split /\t/, $line;
        next unless @f >= 16;
        my $gene = $gene_of_tx{ $f[0] } or next;
        push @{ $hits_of{ $f[0] } }, { ref => $f[1], bits => $f[11], ref_cov => $f[12], qcov => $f[14], qlen => $f[15] };
        $gene_refs{$gene}{ $f[1] } = 1;
    }
    close $in;
}
sub by_bits_desc($$) { my ($left, $right) = @_; return $right->{bits} <=> $left->{bits} || $left->{ref} cmp $right->{ref} }
for my $protein (keys %hits_of) { @{ $hits_of{$protein} } = sort by_bits_desc @{ $hits_of{$protein} } }

# ---------------------------------------------------------------- candidates
# The reference set mixes sources: the species' own transcripts (Trinity ORFs), a close relative
# (Dreissena), more distant ones (Lottia, Capitella). A fragment's best hit overall is often an ORF
# from its own fragmented transcript -- identical and just as short -- which hides that the close
# relative's protein is twice as long. So the shape is judged on the best hit of EACH source: a gene
# is a candidate when, for any source, the best hit covers >= --min_qcov % of the gene and < --max_ref_cov %
# of the reference. Its references are every hit of that shape, best bitscore first (a full-length
# ORF of its own transcript, at ~100% identity, comes first when there is one), at most --max_refs.
sub source_of { my ($ref) = @_; my ($source) = $ref =~ /^([A-Za-z]+)/; return $source // $ref }
my %candidate;   # gene -> { protein, refs => [], qcov, ref_cov, bits, shape_ref }
for my $protein (sort keys %hits_of) {
    my $gene = $gene_of_tx{$protein};
    next if $gene_source{$gene} eq "Mender";
    my (%best_of_source, $shape_hit);
    for my $hit (@{ $hits_of{$protein} }) { $best_of_source{ source_of($hit->{ref}) } //= $hit }
    for my $best (sort by_bits_desc values %best_of_source) {
        next unless $best->{qcov} >= $min_qcov && $best->{ref_cov} < $max_ref_cov;
        $shape_hit = $best;
        last;
    }
    next unless $shape_hit;
    next if $candidate{$gene} && $candidate{$gene}{bits} >= $shape_hit->{bits};
    my (@refs, %seen);
    for my $hit (@{ $hits_of{$protein} }) {
        next unless $hit->{qcov} >= $min_qcov && $hit->{ref_cov} < $max_ref_cov;
        next if $seen{ $hit->{ref} }++;
        push @refs, $hit->{ref};
        last if @refs >= $max_refs;
    }
    $candidate{$gene} = { protein => $protein, refs => \@refs, qcov => $shape_hit->{qcov}, ref_cov => $shape_hit->{ref_cov},
                          bits => $shape_hit->{bits}, shape_ref => $shape_hit->{ref} };
}
# --genes: only these genes are tried (a test set); the rest of the annotation is still read for the absorb check
if (defined $genes_file) {
    open my $in, "<", $genes_file or die "cant open $genes_file: $!\n";
    my %wanted;
    while (my $line = <$in>) { chomp $line; $wanted{$line} = 1 if $line =~ /\S/ }
    close $in;
    for my $gene (keys %candidate) { delete $candidate{$gene} unless $wanted{$gene} }
}
my @candidates = sort keys %candidate;
printf STDERR "extend: %d candidate genes (best hit covers >= %s%% of the gene, < %s%% of the reference)\n",
    scalar(@candidates), $min_qcov, $max_ref_cov;

# ---------------------------------------------------------------- the one-piece "merges" for the rebuild
my $work = "$scratch/extend_work";
system("mkdir", "-p", $work) == 0 or die "cant make $work\n";
my (%new_id_of, %new_tx_of, %extend_id_of);
# Every ID already in the annotation, so a bumped version never collides with one
my %id_taken;
for my $gene (keys %gene_line) { $id_taken{$gene} = 1 }
for my $tx (keys %gene_of_tx) { $id_taken{$tx} = 1 }

# An extended gene is the same gene with a better model: it keeps its ID with the version
# raised by one (BRAPUM1g000146000.1 -> .2), as NCBI does for a changed model. An ID with no
# version gets ".2". The old IDs go into Alias=, so a search by them still finds the gene.
sub next_version {
    my ($id) = @_;
    my ($stem, $version) = $id =~ /^(.*)\.(\d+)$/ ? ($1, $2 + 1) : ($id, 2);
    $version++ while $id_taken{"$stem.$version"};
    $id_taken{"$stem.$version"} = 1;
    return "$stem.$version";
}
{
    open my $placeholder, ">", "$work/placeholder.gff" or die "cant write $work/placeholder.gff: $!\n";
    open my $sources,     ">", "$work/sources.gff"     or die "cant write $work/sources.gff: $!\n";
    open my $table,       ">", "$work/table.tsv"       or die "cant write $work/table.tsv: $!\n";
    print $placeholder "##gff-version 3\n";
    print $table "merge_id\tgenes_in_order\trebuild_candidates\n";
    my $n = 0;
    for my $gene (@candidates) {
        $n++;
        my ($new_id, $extend_id) = (next_version($gene), "extend_$n");
        my $new_tx = defined $first_tx{$gene} ? next_version($first_tx{$gene}) : "$new_id-RA";
        ($new_id_of{$gene}, $new_tx_of{$gene}, $extend_id_of{$gene}) = ($new_id, $new_tx, $extend_id);
        my @f = split /\t/, $gene_line{$gene};
        $f[1] = "Mender";   # the rebuild takes only Mender gene lines
        print $placeholder join("\t", @f[0 .. 7], "ID=$new_id;Name=$new_id;merge_id=$extend_id;merged_from=$gene"), "\n";
        print $placeholder join("\t", @f[0, 1], "mRNA", @f[3 .. 7], "ID=$new_tx;Parent=$new_id"), "\n";
        print $sources "$gene_line{$gene}\n";
        for my $line (@{ $gene_block{$gene} }) { print $sources "$line\n" }
        print $table join("\t", $extend_id, $gene, join(",", @{ $candidate{$gene}{refs} })), "\n";
    }
    close $placeholder;
    close $sources;
    close $table;
}
if (@candidates) {
    my @command = ($perl_bin, $rebuild_script, "--merged_gff", "$work/placeholder.gff", "--removed_gff", "$work/sources.gff",
                   "--merge_table", "$work/table.tsv", "--ref_fa", $ref_fa, "--genome_fa", $genome_fa,
                   "--out", "$work/rebuilt.gff", "--report", "$work/rebuilt.tsv", "--scratch", $work,
                   "--flank", $flank, "--min_prot_cov", $min_prot_cov, "--max_refs", $max_refs, "--threads", $threads,
                   "--miniprot_bin", $miniprot_bin, "--samtools_bin", $samtools_bin,
                   "--exclude_ref_desc", $exclude_ref_desc, "--min_species", $min_species,
                   (defined $ref_species ? ("--ref_species", $ref_species) : ()));
    system(@command) == 0 or die "rebuild_with_miniprot.pl failed: @command\n";
}

# ---------------------------------------------------------------- the rebuilt models
my (%rebuilt_line, %rebuilt_block, %rebuilt_cds, %rebuild_row);
if (@candidates) {
    open my $in, "<", "$work/rebuilt.gff" or die "cant open $work/rebuilt.gff: $!\n";
    my $current;
    while (my $line = <$in>) {
        chomp $line;
        my @f = split /\t/, $line;
        next unless @f >= 9;
        if ($f[2] eq "gene") {
            ($current) = $f[8] =~ /ID=([^;]+)/;
            $rebuilt_line{$current} = $line;
            $rebuilt_block{$current} = [];
            next;
        }
        push @{ $rebuilt_block{$current} }, $line;
        push @{ $rebuilt_cds{$current} }, [$f[3], $f[4]] if $f[2] eq "CDS";
    }
    close $in;
    open my $rows, "<", "$work/rebuilt.tsv" or die "cant open $work/rebuilt.tsv: $!\n";
    my $header = <$rows>;
    chomp $header;
    my @columns = split /\t/, $header;
    while (my $line = <$rows>) {
        chomp $line;
        my %row;
        @row{@columns} = split /\t/, $line;
        $rebuild_row{ $row{new_gene_id} } = \%row;
    }
    close $rows;
}

sub overlaps_any {
    my ($segments, $others) = @_;
    for my $segment (@$segments) {
        for my $other (@$others) {
            return 1 if $segment->[0] <= $other->[1] && $other->[0] <= $segment->[1];
        }
    }
    return 0;
}

# genomic position -> codon position (0, 1, 2) of every CDS base of one transcript
sub codon_positions {
    my ($segments, $strand) = @_;
    my @ordered = sort { $a->[0] <=> $b->[0] } @$segments;
    @ordered = reverse @ordered if $strand eq "-";
    my (%codon_position, $n);
    $n = 0;
    for my $segment (@ordered) {
        my @bases = $segment->[0] .. $segment->[1];
        @bases = reverse @bases if $strand eq "-";
        for my $base (@bases) { $codon_position{$base} = $n++ % 3 }
    }
    return \%codon_position;
}

# total CDS bases of one transcript
sub cds_length {
    my ($segments) = @_;
    my $total = 0;
    for my $segment (@$segments) { $total += $segment->[1] - $segment->[0] + 1 }
    return $total;
}

# fraction of a neighbour's CDS the new model reads in the same frame
sub in_frame_fraction {
    my ($new_segments, $other_segments, $strand) = @_;
    my $new = codon_positions($new_segments, $strand);
    my $other = codon_positions($other_segments, $strand);
    return 0 unless %$other;
    my $in_frame = 0;
    for my $base (keys %$other) {
        $in_frame++ if defined $new->{$base} && $new->{$base} == $other->{$base};
    }
    return $in_frame / scalar(keys %$other);
}

# same-strand genes on the chromosome, for the absorb check
my %genes_on;
for my $gene (keys %gene_line) { push @{ $genes_on{"$gene_chr{$gene}:$gene_strand{$gene}"} }, $gene }

# ---------------------------------------------------------------- decide, gene by gene
my (%extended, %absorbed_by, %result);
for my $gene (@candidates) {
    my $new_id = $new_id_of{$gene};
    my $row = $rebuild_row{$new_id} // {};
    my %out = (gene => $gene, new_gene_id => $new_id, extend_id => $extend_id_of{$gene}, protein => $candidate{$gene}{protein}, shape_ref => $candidate{$gene}{shape_ref},
               gene_cov_pct => $candidate{$gene}{qcov}, ref_cov_pct => $candidate{$gene}{ref_cov},
               rebuild_ref => $row->{rebuild_ref} // ".", ref_rank => $row->{ref_rank} // ".", refs_tried => $row->{refs_tried} // ".",
               prot_cov => $row->{prot_cov} // ".", identity => $row->{identity} // ".", region => $row->{region} // ".",
               absorbed => ".", result => "NOT_EXTENDED", reason => ".");
    $result{$gene} = \%out;
    if ($absorbed_by{$gene}) {
        $out{reason} = "ABSORBED_BY:$absorbed_by{$gene}";
        next;
    }
    if (($row->{result} // "") ne "SUPPORTED") {
        $out{reason} = "NOT_SUPPORTED:" . ($row->{reason} // "no alignment");
        next;
    }
    # every same-strand gene the new CDS overlaps is a piece of the same gene -- or the extension is wrong
    my @absorb;
    my $blocked;
    for my $other (sort @{ $genes_on{"$gene_chr{$gene}:$gene_strand{$gene}"} }) {
        next if $other eq $gene;
        next unless overlaps_any($rebuilt_cds{$new_id} // [], $cds_of_gene{$other} // []);
        my $other_refs = exists $gene_refs{$other} ? $gene_refs{$other} : {};
        if ($gene_source{$other} eq "Mender") {
            $blocked = "OVERLAPS_MERGED_GENE:$other";
        } elsif ($extended{$other} || $absorbed_by{$other}) {
            $blocked = "OVERLAPS_EXTENDED_GENE:$other";
        } elsif ($other_refs->{ $row->{rebuild_ref} } || !%$other_refs) {
            # a piece of the same gene (hits the same reference) or no sign of a gene of its own (no hit):
            # absorb only if the new model contains it -- reads >= --min_in_frame of its CDS in frame
            # and is not shorter than it. Otherwise a short fragment's model would replace a longer,
            # better neighbour (BRAPUM: a 1,578 aa model swallowed a complete 4,058 aa STARD9).
            my $new_cds_length = cds_length($rebuilt_cds{$new_id} // []);
            my $other_cds_length = cds_length($first_tx_cds{$other} // []);
            if ($other_cds_length > $new_cds_length) {
                $blocked = "OVERLAPS_OTHER_GENE:$other:longer_than_model";
            } elsif (in_frame_fraction($rebuilt_cds{$new_id} // [], $first_tx_cds{$other} // [], $gene_strand{$gene}) < $min_in_frame) {
                $blocked = "OVERLAPS_OTHER_GENE:$other:not_in_frame";
            } else {
                push @absorb, $other;
                next;
            }
        } else {
            $blocked = "OVERLAPS_OTHER_GENE:$other";   # hits a different reference: a gene of its own
        }
        last;
    }
    if ($blocked) {
        $out{reason} = $blocked;
        next;
    }
    $out{result} = "EXTENDED";
    $out{absorbed} = @absorb ? join(",", @absorb) : ".";
    $extended{$gene} = [@absorb];
    for my $other (@absorb) { $absorbed_by{$other} = $gene }
}

# ---------------------------------------------------------------- write
open my $out, ">", $out_gff or die "cant write $out_gff: $!\n";
for my $item (@items) {
    if ($item->[0] eq "line") { print $out "$item->[1]\n"; next }
    my $gene = $item->[1];
    next if $absorbed_by{$gene};
    if (my $absorb = $extended{$gene}) {
        my $new_id = $new_id_of{$gene};
        my @f = split /\t/, $rebuilt_line{$new_id};
        my $from = join(",", $gene, @$absorb);
        $f[8] =~ s/merged_from=[^;]+/merged_from=$from/;
        $f[8] .= ";extended_from=$gene" . (@$absorb ? ";absorbed=" . join(",", @$absorb) : "");
        # the old gene ID and every absorbed gene's ID stay searchable
        $f[8] .= ";Alias=$from";
        print $out join("\t", @f), "\n";
        for my $line (@{ $rebuilt_block{$new_id} }) {
            # the transcript keeps its old ID as an alias too
            if (defined $first_tx{$gene} && $line =~ /\tmRNA\t/ && $line =~ /ID=\Q$new_tx_of{$gene}\E(;|$)/) {
                $line .= ";Alias=$first_tx{$gene}";
            }
            print $out "$line\n";
        }
        next;
    }
    print $out "$gene_line{$gene}\n";
    for my $line (@{ $gene_block{$gene} }) { print $out "$line\n" }
}
close $out;

# the replaced genes, for step 8 to restore when an extension fails
open my $removed, ">>", $removed_gff or die "cant append to $removed_gff: $!\n";
print $removed "# Genes replaced by extend_genes.pl\n";
for my $gene (sort keys %extended) {
    for my $source ($gene, @{ $extended{$gene} }) {
        print $removed "$gene_line{$source}\n";
        for my $line (@{ $gene_block{$source} }) { print $removed "$line\n" }
    }
}
close $removed;

if (defined $log) {
    open my $log_fh, ">>", $log or die "cant append to $log: $!\n";
    for my $gene (sort keys %extended) {
        print $log_fh join("\t", $extend_id_of{$gene}, $new_id_of{$gene}, join(",", $gene, @{ $extended{$gene} })), "\n";
    }
    close $log_fh;
}

my @report_columns = qw(extend_id gene new_gene_id protein shape_ref gene_cov_pct ref_cov_pct rebuild_ref ref_rank refs_tried
                        prot_cov identity region absorbed result reason);
open my $rep, ">", $report or die "cant write $report: $!\n";
print $rep join("\t", @report_columns), "\n";
for my $gene (@candidates) {
    my @values;
    for my $column (@report_columns) { push @values, $result{$gene}{$column} }
    print $rep join("\t", @values), "\n";
}
close $rep;
my %count;
for my $gene (@candidates) { $count{ $result{$gene}{result} }++ }
my $n_absorbed = scalar keys %absorbed_by;
printf STDERR "extend: %d extended (%d neighbouring pieces absorbed), %d not extended\n",
    $count{EXTENDED} // 0, $n_absorbed, $count{NOT_EXTENDED} // 0;
