#!/usr/bin/perl
use strict;
use warnings;
use Getopt::Long;

## rebuild_with_miniprot.pl
##
## Rebuilds each Mender-merged gene from protein evidence, and says whether that
## evidence supports the merge at all.
##
## merge_split_genes.pl joins the source fragments' own exons, so the joined
## "intron" runs from one fragment's last codon to the next fragment's start
## codon (no real splice sites) and any exon the original annotation missed at
## the break is still missing. Here a reference protein the fragments tiled
## against is aligned to the merged locus with miniprot (spliced
## protein-to-genome alignment). A true split gives ONE
## alignment covering most of the reference protein and every source fragment,
## with real splice sites, no frameshift and no in-frame stop: that alignment
## becomes the merged gene's model. Two different genes joined by mistake give an
## alignment that covers only one of them.
##
## Per merged gene (Mender gene lines in the merged GFF):
##   region  = merged gene span +/- --flank bp (clipped to the sequence)
##   proteins = rebuild_candidates of its merge_id in the merge table (ranked by
##              find_split_genes.pl: most chain genes, then identity-weighted
##              coverage), or tiling_ref when the table has no rebuild_candidates
##              column
##   miniprot --gff on (region, protein), one candidate at a time, best-ranked first,
##   at most --max_refs; the Rank=1 alignment is judged, and the first SUPPORTED
##   candidate is used. A distant reference aligned to the genome makes spurious
##   frameshifts; a closer one of the same family often aligns cleanly:
##     SUPPORTED     protein coverage >= --min_prot_cov, no frameshift (fs:i:0),
##                   no in-frame stop (st:i:0), on the merged gene's strand, and its CDS
##                   overlaps the CDS of every source gene (any of its transcripts; the
##                   gene's span when its CDS is unknown)
##                   the alignment identity is >= --min_identity (default 0.50: under it
##                   the reference is a distant relative or a paralog's transcript, and
##                   the exons it places are not evidence);
##                   every source gene keeps >= --min_piece_kept (default 0.50) of its CDS
##                   in the model (a piece that aligns over a third of itself is cut down
##                   to that third: a complete gene trimmed to join its neighbour);
##                   and the model does not run into a gene outside the merge, unless that
##                   gene is one more piece of the same gene (see Neighbours below)
##     NOT_SUPPORTED otherwise (the reason is recorded)
##   SUPPORTED:     the gene's transcripts are replaced by the miniprot model: one
##                  mRNA, phases from miniprot; gene span = model. miniprot gives the CDS
##                  only; UTRs come back from the source genes (see UTRs below)
##   NOT_SUPPORTED: no candidate supports it; the placeholder model is kept and
##                  validate_merge_translation.pl fails it (NO_PROTEIN_SPAN). The
##                  best-ranked candidate's alignment is what is reported.
## Every candidate must itself tile the fragments (find_split_genes.pl lists only
## references hitting two or more of them), and SUPPORTED always needs one
## alignment covering every source gene, so trying several does not let an
## unrelated protein through.
## Neighbours: the region is the merged gene +/- the flank, so the reference can align into
## a same-strand gene next to the merge. Detection misses a piece whose alignment on the
## reference is more than the tiling gap away from the others; miniprot finds the exon in
## between and reaches it. Such a gene is ABSORBED into the merge when
##   - it has a DIAMOND hit (step 2, --diamond) to the reference the model is built from, or
##   - it has no DIAMOND hit at all and the model reads >= --min_in_frame (0.50) of its CDS
##     in the same reading frame (a small model sitting on an exon of the gene), or
##   - it has no DIAMOND hit at all and >= --min_inside (0.90) of its CDS lies inside the
##     model's CDS, in any frame (a short ORF called on top of a coding exon, in another
##     frame: no similarity to anything, and two genes do not share an exon on one strand).
## Any other overlapped gene is a gene of its own: overlaps_other_gene:<id>, NOT_SUPPORTED
## with this reference (the next candidate is tried). A gene of another merge, or one
## already absorbed by another merge, also blocks (overlaps_merged_gene, overlaps_absorbed_gene).
## Without --diamond every overlapped gene blocks. An absorbed gene is added to merged_from
## (and absorbed=), left out of --out and appended to --removed_gff, so a merge that later
## fails gives it back with the other source genes. It counts as an end piece for the
## start / stop codon and the UTRs.
## Ends of a protein-built model. A protein alignment starts and ends where the reference
## aligns, which need not be a start or stop codon. In order:
##   1. the end piece's own start (stop) codon, when the model's end lies inside that piece's
##      CDS in its reading frame (start_codon / stop_codon = from_fragment:<transcript>);
##   2. a walk in the genome, in frame, in continuous sequence (no splice is assumed): upstream
##      to the nearest ATG met before any stop codon, within --max_start_walk nt (default 300):
##      start_codon=extended_upstream:<n>nt; downstream to the first stop codon within
##      --max_stop_walk nt (default 150): stop_codon=extended_downstream:<n>nt. The extension
##      is not made when it would enter the CDS of another gene;
##   3. otherwise the end is left as it is: start_codon=incomplete / stop_codon=absent.
## completeness=complete | 5prime_partial | 3prime_partial | partial on the gene says which.
## A stop met first on the way upstream means an exon is missing there; no protein can place
## it, and none is guessed.
## Part of a chain. When no reference supports a merge of three or more pieces, but one model
## fails for a single reason -- it covers some of the pieces and not the others -- and the
## pieces it covers are two or more, next to each other in the chain, that model is used for
## those pieces: merged_from lists them, dropped_pieces= the others, which go back into the
## annotation as the genes they were.
## UTRs: a protein has none, so a rebuilt model is CDS-only unless its ends are the source
## genes' ends. When the rebuilt start codon is at the same genome position as the 5' source
## gene's CDS start, that gene's 5' UTR (its exons upstream of the start, and the untranslated
## part of the first coding exon) is put back; the same for the 3' UTR when the rebuilt CDS
## ends where the 3' source gene's CDS ends (miniprot's CDS includes the stop codon, as the
## source's does). A UTR is never moved to a start or stop that differs: it would sit inside
## the new CDS or away from it. Recorded as utr5= / utr3= from_fragment:<transcript> | none,
## with five_prime_UTR / three_prime_UTR features.
## Isoforms: a rebuilt gene has ONE transcript. The reference protein defines one coding
## model; alternative splicing is evidence it cannot give. Source transcripts contribute only
## the ends (start / stop codon completion, UTRs), each from the first transcript of the end
## fragment, longest CDS first, that fits there; the notes name it (from_fragment:<transcript>).
## When a source gene had several transcripts (the placeholder carried their N x M
## cross-product), the gene records placeholder_transcripts=, source_isoforms=<gene>:<n>, and
## isoforms_not_used= (the multi-isoform source transcripts nothing was taken from), so no
## isoform is dropped silently.
## Own transcripts (--transcripts_fa, --transcript_orfs): a candidate that is an ORF of the
## species' own transcripts is rebuilt from the TRANSCRIPT, aligned as nucleotides (minimap2
## -x splice): the ORF at >= --min_transcript_identity (0.95), aligned over its whole length,
## and reading in the genome from ATG to stop. The model takes the transcript's exons (its
## start, stop and UTRs): rebuild_evidence=own_transcript, model_source=transcript. When the
## transcript does not align as a whole, the ORF's protein is tried with miniprot under the
## same identity rule: rebuild_evidence=own_transcript_orf (CDS only). A protein of another
## species: rebuild_evidence=protein.
## Attributes on the gene (and mRNA): miniprot_support=SUPPORTED|NOT_SUPPORTED:<reason>,
## miniprot_ref, miniprot_ref_rank (1 = best-ranked candidate), miniprot_refs_tried,
## miniprot_prot_cov, miniprot_identity, miniprot_positive.
## Report (--report, one row per merged gene): rebuild_ref is the reference the model
## was rebuilt from (SUPPORTED), or the best-ranked candidate whose alignment is
## reported (NOT_SUPPORTED); rebuild_ref_desc is its description from --ref_fa; refs_failed
## lists the candidates tried before it and why each failed (ref=reason|ref=reason);
## absorbed lists the neighbouring genes taken into the merge.
## A miniprot or samtools run that fails (non-zero exit) stops the script: a crash is not
## reported as no_alignment.
##
## Usage:
##   perl rebuild_with_miniprot.pl --merged_gff merges.gff --removed_gff removed.gff \
##        --merge_table merge_candidates.txt \
##        --ref_fa ref.fa --genome_fa genome.fa --out merges.miniprot.gff --report miniprot.tsv
##        [--flank 5000] [--min_prot_cov 0.80] [--miniprot_bin miniprot] [--samtools_bin samtools]
##        [--threads 1] [--scratch DIR] [--max_refs 10] [--min_identity 0.50]
##        [--min_piece_kept 0.50] [--diamond diamond.out] [--min_in_frame 0.50] [--min_inside 0.90]

my ($merged_gff, $merge_table, $ref_fa, $genome_fa, $out_gff, $report, $removed_gff);
my $flank        = 5000;
my $min_prot_cov = 0.80;
my $miniprot_bin = "miniprot";
my $samtools_bin = "samtools";
my $threads      = 1;
my $scratch      = ".";
my $min_identity   = 0.50;   # miniprot alignment identity a reference must reach
my $min_piece_kept = 0.50;   # fraction of each source gene's CDS the model must keep
my $min_in_frame   = 0.50;   # a neighbour with no DIAMOND hit is absorbed when this much of its CDS is read in frame
my $min_inside     = 0.90;   # ... or when this much of its CDS lies inside the model's CDS, in any frame
my ($transcripts_fa, $transcript_orfs);   # the species' own transcripts and their ORF table (prepare_transcripts.pl)
my $minimap2_bin = "minimap2";
my $min_transcript_identity = 0.95;       # an own transcript must align at this identity: below it, it is another locus's transcript
my $max_start_walk = 300;    # nt walked upstream, in frame, for an ATG
my $max_stop_walk  = 150;    # nt walked downstream, in frame, for a stop codon
my $diamond;                 # step 2's DIAMOND output: which references each gene hits (neighbour check)
my $max_refs     = 10;   # = the candidates find_split_genes.pl writes; often several isoforms of one gene
GetOptions(
    "merged_gff=s"   => \$merged_gff,
    "removed_gff=s"  => \$removed_gff,
    "merge_table=s"  => \$merge_table,
    "ref_fa=s"       => \$ref_fa,
    "genome_fa=s"    => \$genome_fa,
    "out=s"          => \$out_gff,
    "report=s"       => \$report,
    "flank=i"        => \$flank,
    "min_prot_cov=f" => \$min_prot_cov,
    "miniprot_bin=s" => \$miniprot_bin,
    "samtools_bin=s" => \$samtools_bin,
    "threads=i"      => \$threads,
    "scratch=s"      => \$scratch,
    "max_refs=i"     => \$max_refs,
    "min_identity=f"   => \$min_identity,
    "min_piece_kept=f" => \$min_piece_kept,
    "min_in_frame=f"   => \$min_in_frame,
    "min_inside=f"     => \$min_inside,
    "max_start_walk=i" => \$max_start_walk,
    "max_stop_walk=i"  => \$max_stop_walk,
    "diamond=s"        => \$diamond,
    "transcripts_fa=s"  => \$transcripts_fa,
    "transcript_orfs=s" => \$transcript_orfs,
    "minimap2_bin=s"    => \$minimap2_bin,
    "min_transcript_identity=f" => \$min_transcript_identity,
) or die "Error in options\n";
for my $required ([merged_gff => $merged_gff], [removed_gff => $removed_gff], [merge_table => $merge_table], [ref_fa => $ref_fa],
                  [genome_fa => $genome_fa], [out => $out_gff], [report => $report]) {
    die "--$required->[0] is required\n" unless defined $required->[1];
}
die "--max_refs must be at least 1\n" if $max_refs < 1;
die "--transcripts_fa and --transcript_orfs go together\n" if defined $transcripts_fa xor defined $transcript_orfs;
die "genome index $genome_fa.fai missing (samtools faidx $genome_fa)\n" unless -e "$genome_fa.fai";

# sequence lengths, for clipping the flank
my %seq_len;
open my $fai, "<", "$genome_fa.fai" or die "cant open $genome_fa.fai: $!\n";
while (my $line = <$fai>) { my ($name, $len) = split /\t/, $line; $seq_len{$name} = $len }
close $fai;

# merge_id -> reference proteins to try, best-ranked first: rebuild_candidates, then
# tiling_ref (already in the list when find_split_genes.pl wrote it)
my %candidates;
open my $mt, "<", $merge_table or die "cant open $merge_table: $!\n";
my $hdr_line = <$mt>;
chomp $hdr_line;
my @hdr = split /\t/, $hdr_line;
my %col;
for my $i (0 .. $#hdr) { $col{ $hdr[$i] } = $i }
die "merge table needs merge_id and rebuild_candidates or tiling_ref columns\n"
    unless defined $col{merge_id} && (defined $col{rebuild_candidates} || defined $col{tiling_ref});
while (my $line = <$mt>) {
    chomp $line;
    my @f = split /\t/, $line;
    my $listed = defined $col{rebuild_candidates} ? ($f[ $col{rebuild_candidates} ] // "") : "";
    my $tiling = defined $col{tiling_ref} ? ($f[ $col{tiling_ref} ] // "") : "";
    my @refs;
    my %seen;
    for my $ref (split(/,/, $listed), $tiling) {
        next if $ref eq "" || $ref eq "?" || $seen{$ref}++;
        push @refs, $ref;
    }
    splice @refs, $max_refs if @refs > $max_refs;
    $candidates{ $f[ $col{merge_id} ] } = \@refs;
}
close $mt;

# reference proteins needed
my %wanted;
for my $refs (values %candidates) {
    for my $ref (@$refs) { $wanted{$ref} = 1 }
}
# own-transcript ORFs among the candidates: orf id -> { transcript, start, end, strand, aa }
my %own_orf;
if (defined $transcript_orfs) {
    open my $ot, "<", $transcript_orfs or die "cant open $transcript_orfs: $!\n";
    my $orf_header = <$ot>;
    while (my $line = <$ot>) {
        chomp $line;
        my ($orf_id, $transcript, $start, $end, $strand, $aa) = split /\t/, $line;
        next unless defined $aa && $wanted{$orf_id};
        $own_orf{$orf_id} = { transcript => $transcript, start => $start, end => $end, strand => $strand, aa => $aa };
    }
    close $ot;
}
# the nucleotide sequences of those transcripts
my %transcript_seq;
if (%own_orf) {
    my %wanted_transcript;
    for my $orf (values %own_orf) { $wanted_transcript{ $orf->{transcript} } = 1 }
    open my $tf, "<", $transcripts_fa or die "cant open $transcripts_fa: $!\n";
    my $tid;
    while (my $line = <$tf>) {
        chomp $line;
        if ($line =~ /^>(\S+)/) {
            $tid = $wanted_transcript{$1} ? $1 : undef;
            $transcript_seq{$tid} = "" if defined $tid;
            next;
        }
        $transcript_seq{$tid} .= $line if defined $tid;
    }
    close $tf;
}
my %CODON;
{
    my @bases = qw(T C A G);
    my $amino = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    my $i = 0;
    for my $first (@bases) { for my $second (@bases) { for my $third (@bases) {
        $CODON{"$first$second$third"} = substr($amino, $i, 1);
        $i++;
    } } }
}
sub translate_dna {
    my ($dna) = @_;
    my $protein = "";
    for (my $pos = 0; $pos + 3 <= length $dna; $pos += 3) { $protein .= $CODON{ substr($dna, $pos, 3) } // "X" }
    return $protein;
}
sub revcomp_dna {
    my ($dna) = @_;
    my $reversed = reverse $dna;
    $reversed =~ tr/ACGTacgt/TGCAtgca/;
    return $reversed;
}

# descriptions as find_split_genes.pl reads them: gene_symbol: and description: fields
my (%ref_seq, %ref_desc, $id);
open my $rf, "<", $ref_fa or die "cant open $ref_fa: $!\n";
while (my $line = <$rf>) {
    chomp $line;
    if ($line =~ /^>(\S+)/) {
        $id = $wanted{$1} ? $1 : undef;
        next unless defined $id;
        $ref_seq{$id} = "";
        my ($symbol)  = $line =~ /gene_symbol:(\S+)/;
        my ($text)    = $line =~ /description:(.+?)(?:\s+\[|$)/;
        my @parts;
        for my $part ($symbol, $text) { push @parts, $part if defined $part }
        $ref_desc{$id} = @parts ? join(" | ", @parts) : ".";
        next;
    }
    $ref_seq{$id} .= $line if defined $id;
}
close $rf;

# read the merged GFF: Mender gene blocks (gene line, then its mRNA and children) and everything else
my (@order, %block, %gene_info);
# genes outside the merges (for the neighbour check): span, strand, transcripts with CDS and exons
my (%other_info, %other_tx_gene, %other_tx_cds, %other_tx_exons, %other_lines);
my ($current, $other_gene);
open my $in, "<", $merged_gff or die "cant open $merged_gff: $!\n";
while (my $line = <$in>) {
    chomp $line;
    my @f = split /\t/, $line;
    if (@f >= 9 && $f[2] eq "gene") {
        my ($gid) = $f[8] =~ /ID=([^;]+)/;
        if ($f[1] eq "Mender") {
            my ($mid) = $f[8] =~ /merge_id=([^;]+)/;
            my ($from) = $f[8] =~ /merged_from=([^;]+)/;
            $current = $gid;
            $gene_info{$gid} = { line => $line, chr => $f[0], start => $f[3], end => $f[4], strand => $f[6],
                                 merge_id => $mid, sources => [ split /,/, $from // "" ] };
            push @order, ["mender", $gid];
            $other_gene = undef;
            next;
        }
        $current = undef;
        $other_gene = $gid;
        $other_info{$gid} = { chr => $f[0], start => $f[3], end => $f[4], strand => $f[6] } if defined $gid;
    } elsif (@f >= 9 && defined $current) {
        push @{ $block{$current} }, $line;
        next;
    } elsif ($line =~ /^#/ || @f < 9) {
        $current = undef if $line !~ /^#/;
        $other_gene = undef if $line !~ /^#/;
    } elsif (defined $other_gene) {
        my ($fid)    = $f[8] =~ /ID=([^;]+)/;
        my ($parent) = $f[8] =~ /Parent=([^;]+)/;
        if ($f[2] eq "mRNA" && defined $fid)        { $other_tx_gene{$fid} = $other_gene }
        elsif ($f[2] eq "CDS" && defined $parent)   { push @{ $other_tx_cds{$parent} }, [$f[3], $f[4], ($f[7] =~ /^[012]$/ ? $f[7] : 0)] }
        elsif ($f[2] eq "exon" && defined $parent)  { push @{ $other_tx_exons{$parent} }, [$f[3], $f[4]] }
    }
    if (@f >= 9 && defined $other_gene) {
        push @{ $other_lines{$other_gene} }, $line;
        push @order, ["line", $line, $other_gene];
        next;
    }
    push @order, ["line", $line];
}
close $in;

# source gene spans: the source genes are gone from the merged GFF; merge_split_genes.pl
# wrote them (with their merge group) to its removed-genes GFF
my %source_span;   # source gene id -> [start, end]
my (%tx_gene, %tx_cds, %tx_exons);   # source transcript -> gene; -> [[start, end, phase]]; -> [[start, end]]
my %transcripts_of;                  # source gene -> [its transcripts]
my %removed_lines;                   # source gene -> its lines, to put a dropped piece back
my $removed_gene;
open my $rm, "<", $removed_gff or die "cant open $removed_gff: $!\n";
while (my $line = <$rm>) {
    chomp $line;
    my @f = split /\t/, $line;
    next unless @f >= 9;
    my ($fid) = $f[8] =~ /ID=([^;]+)/;
    my ($parent) = $f[8] =~ /Parent=([^;]+)/;
    $removed_gene = $fid if $f[2] eq "gene";
    push @{ $removed_lines{$removed_gene} }, $line if defined $removed_gene;
    if ($f[2] eq "gene") {
        $source_span{$fid} = [$f[3], $f[4]] if defined $fid;
    } elsif ($f[2] eq "mRNA" && defined $fid && defined $parent) {
        $tx_gene{$fid} = $parent;
        push @{ $transcripts_of{$parent} }, $fid;
    } elsif ($f[2] eq "CDS" && defined $parent) {
        push @{ $tx_cds{$parent} }, [$f[3], $f[4], ($f[7] =~ /^[012]$/ ? $f[7] : 0)];
    } elsif ($f[2] eq "exon" && defined $parent) {
        push @{ $tx_exons{$parent} }, [$f[3], $f[4]];
    }
}
close $rm;
# per source gene, its transcripts (CDS and exons), longest CDS first: the ends of a
# rebuilt model are completed (start / stop codon) and given UTRs from the first transcript
# of the end fragment that fits there -- not blindly the longest, which in a multi-isoform
# gene can be an alternative ORF that has nothing to do with the rebuilt model
my %source_txs;
sub by_cds_length_desc($$) { my ($left, $right) = @_; return $right->{len} <=> $left->{len} || $left->{tx} cmp $right->{tx} }
for my $tx (sort keys %tx_cds) {
    my $gene = $tx_gene{$tx} // next;
    my $len = 0;
    for my $seg (@{ $tx_cds{$tx} }) { $len += $seg->[1] - $seg->[0] + 1 }
    push @{ $source_txs{$gene} }, { len => $len, cds => $tx_cds{$tx}, exons => $tx_exons{$tx} // [], tx => $tx };
}
for my $gene (keys %source_txs) { @{ $source_txs{$gene} } = sort by_cds_length_desc @{ $source_txs{$gene} } }

# ---- the genes around the merges: their transcripts, the references they hit ----
my %other_txs;   # gene -> [its transcripts' ids]
for my $tx (sort keys %other_tx_gene) { push @{ $other_txs{ $other_tx_gene{$tx} } }, $tx }
my %others_on;   # "chr:strand" -> [genes outside the merges]
for my $gene (sort keys %other_info) { push @{ $others_on{"$other_info{$gene}{chr}:$other_info{$gene}{strand}"} }, $gene }
my %menders_on;  # "chr:strand" -> [merged genes]
for my $gid (sort keys %gene_info) { push @{ $menders_on{"$gene_info{$gid}{chr}:$gene_info{$gid}{strand}"} }, $gid }
# the CDS segments of a merged gene's placeholder transcripts
sub placeholder_cds {
    my ($gid) = @_;
    my @segments;
    for my $line (@{ $block{$gid} // [] }) {
        my @f = split /\t/, $line;
        push @segments, [$f[3], $f[4]] if $f[2] eq "CDS";
    }
    return @segments;
}
# gene -> { reference => 1 } from step 2's DIAMOND output (queries are transcript / protein ids)
my %gene_refs;
if (defined $diamond) {
    open my $dm, "<", $diamond or die "cant open $diamond: $!\n";
    while (my $line = <$dm>) {
        chomp $line;
        my ($query, $subject) = split /\t/, $line;
        next unless defined $subject;
        my $gene = $other_tx_gene{$query} // (exists $other_info{$query} ? $query : undef);
        $gene_refs{$gene}{$subject} = 1 if defined $gene;
    }
    close $dm;
}
my %absorbed_by;   # gene outside the merges -> the merged gene that took it in

# do two segment lists share a base?
sub segments_overlap {
    my ($segments, $others) = @_;
    for my $segment (@$segments) {
        for my $other (@$others) {
            return 1 if $segment->[0] <= $other->[1] && $other->[0] <= $segment->[1];
        }
    }
    return 0;
}
# bases shared by two segment lists (each list without overlaps of its own)
sub shared_bases {
    my ($segments, $others) = @_;
    my $shared = 0;
    for my $segment (@$segments) {
        for my $other (@$others) {
            my $from = $segment->[0] > $other->[0] ? $segment->[0] : $other->[0];
            my $to   = $segment->[1] < $other->[1] ? $segment->[1] : $other->[1];
            $shared += $to - $from + 1 if $to >= $from;
        }
    }
    return $shared;
}
# genome position -> codon position (0, 1, 2) of every CDS base; $first_phase bases at the
# 5' end belong to a codon that started before the CDS
sub codon_positions {
    my ($segments, $strand, $first_phase) = @_;
    my %codon_position;
    my $n = -($first_phase // 0);
    for my $segment (transcription_order($strand, @$segments)) {
        my @bases = $segment->[0] .. $segment->[1];
        @bases = reverse @bases if $strand eq "-";
        for my $base (@bases) { $codon_position{$base} = $n % 3; $n++ }
    }
    return \%codon_position;
}
# fraction of a transcript's CDS bases that the model reads in the same reading frame
sub in_frame_fraction {
    my ($model_positions, $other_segments, $strand) = @_;
    my @ordered = transcription_order($strand, @$other_segments);
    return 0 unless @ordered;
    my $other_positions = codon_positions(\@ordered, $strand, $ordered[0][2]);
    my ($same, $total) = (0, 0);
    for my $base (keys %$other_positions) {
        $total++;
        $same++ if defined $model_positions->{$base} && $model_positions->{$base} == $other_positions->{$base};
    }
    return $total ? $same / $total : 0;
}
sub cds_length { my $length = 0; for my $segment (@_) { $length += $segment->[1] - $segment->[0] + 1 } return $length }
# a gene's transcript with the longest CDS, among the genes outside the merges
sub longest_other_tx {
    my ($gene) = @_;
    my ($best, $best_length);
    for my $tx (@{ $other_txs{$gene} // [] }) {
        my $length = cds_length(@{ $other_tx_cds{$tx} // [] });
        ($best, $best_length) = ($tx, $length) if !defined $best || $length > $best_length;
    }
    return $best;
}

# source genes by their start on the genome, then id
sub by_source_start($$) {
    my ($left, $right) = @_;
    return ($source_span{$left} // [0])->[0] <=> ($source_span{$right} // [0])->[0] || $left cmp $right;
}
# segment comparators for sort ([start, end, ...]); sort passes the two elements in @_
sub by_start_ascending($$) { my ($left, $right) = @_; return $left->[0] <=> $right->[0] }
sub by_end_descending($$)  { my ($left, $right) = @_; return $right->[1] <=> $left->[1] }

# copies of the segments, in transcription order (5' to 3' on the strand)
sub transcription_order {
    my ($strand, @segments) = @_;
    my @copies;
    for my $seg (@segments) { push @copies, [@$seg] }
    my @ordered = $strand eq "-" ? sort(by_end_descending @copies) : sort(by_start_ascending @copies);
    return @ordered;
}

# index of the segment holding genome position $pos, or undef
sub segment_holding {
    my ($pos, $segments) = @_;
    for my $i (0 .. $#$segments) {
        return $i if $segments->[$i][0] <= $pos && $pos <= $segments->[$i][1];
    }
    return undef;
}

# the source gene at the 5' (or 3') end of the merged gene, among those with a known span and CDS
sub end_source {
    my ($which, $strand, @sources) = @_;
    my $want_low = ($which eq "5prime") == ($strand ne "-");   # lowest start: 5' on +, 3' on -
    my ($best, $best_pos);
    for my $sg (@sources) {
        next unless $source_span{$sg} && $source_txs{$sg};
        my $pos = $want_low ? $source_span{$sg}[0] : $source_span{$sg}[1];
        if (!defined $best || ($want_low ? $pos < $best_pos : $pos > $best_pos)) { ($best, $best_pos) = ($sg, $pos) }
    }
    return $best;
}

# A source transcript's UTR at one end of its CDS: $boundary is its first coding base
# ("5prime") or last ("3prime"). Returns the genome coordinate the terminal coding exon
# extends to (the UTR part of the exon holding the boundary; undef if it has none) and the
# whole UTR exons beyond it, in transcription order.
sub source_utr {
    my ($which, $strand, $boundary, $exons) = @_;
    my $below = ($which eq "5prime") == ($strand ne "-");   # the UTR lies at lower coordinates
    my ($extend, @whole);
    for my $exon (@$exons) {
        if ($below) {
            if    ($exon->[1] < $boundary)                            { push @whole, [@$exon] }
            elsif ($exon->[0] < $boundary && $boundary <= $exon->[1]) { $extend = $exon->[0] }
        } else {
            if    ($exon->[0] > $boundary)                            { push @whole, [@$exon] }
            elsif ($exon->[0] <= $boundary && $boundary < $exon->[1]) { $extend = $exon->[1] }
        }
    }
    return ($extend, transcription_order($strand, @whole));
}

# genome bases chr:start-end (1-based), on the given strand (reverse complement on -)
sub genome_bases {
    my ($chr, $start, $end, $strand) = @_;
    my @lines = `$samtools_bin faidx $genome_fa '$chr:$start-$end'`;
    die "samtools faidx $genome_fa $chr:$start-$end failed (exit " . ($? >> 8) . ")\n" if $? != 0;
    shift @lines;
    chomp @lines;
    my $seq = uc join("", @lines);
    if ($strand eq "-") { $seq = reverse $seq; $seq =~ tr/ACGT/TGCA/ }
    return $seq;
}

# the first codon of a segment in transcription order, and the last
sub first_codon_of { my ($chr, $seg, $strand) = @_; return genome_bases($chr, ($strand eq "-" ? ($seg->[1] - 2, $seg->[1]) : ($seg->[0], $seg->[0] + 2)), $strand) }
sub last_codon_of  { my ($chr, $seg, $strand) = @_; return genome_bases($chr, ($strand eq "-" ? ($seg->[0], $seg->[0] + 2) : ($seg->[1] - 2, $seg->[1])), $strand) }

# GFF3 phases in transcription order from the first CDS's phase (list of [start, end, phase])
sub set_phases {
    my ($tx, $first_phase) = @_;
    my $coding = -$first_phase;
    for my $c (@$tx) {
        $c->[2] = (3 - $coding % 3) % 3;
        $coding += $c->[1] - $c->[0] + 1;
    }
}

# nt from $first_base (the first base of the model's first codon) upstream to the first base
# of the nearest in-frame ATG met before any stop codon, within $max_start_walk; undef if a
# stop comes first or no ATG is met
sub walk_to_start {
    my ($chr, $first_base, $strand) = @_;
    my $window = $max_start_walk - $max_start_walk % 3;
    my $upstream;
    if ($strand eq "-") {
        my $to = $first_base + $window;
        $to = $seq_len{$chr} if defined $seq_len{$chr} && $to > $seq_len{$chr};
        return undef if $to <= $first_base;
        $upstream = genome_bases($chr, $first_base + 1, $to, "-");
    } else {
        my $from = $first_base - $window;
        $from = 1 if $from < 1;
        return undef if $from >= $first_base;
        $upstream = genome_bases($chr, $from, $first_base - 1, "+");
    }
    # read 5' to 3' on the gene's strand: the codon just upstream of the model is the last one
    for (my $walked = 3; $walked <= length $upstream; $walked += 3) {
        my $codon = substr($upstream, length($upstream) - $walked, 3);
        return undef if $codon =~ /^(?:TAA|TAG|TGA)$/;
        return $walked if $codon eq "ATG";
    }
    return undef;
}
# nt from $last_base (the last base of the model's last codon) downstream to the last base of
# the first in-frame stop codon, within $max_stop_walk; undef if none is met
sub walk_to_stop {
    my ($chr, $last_base, $strand) = @_;
    my $window = $max_stop_walk - $max_stop_walk % 3;
    my $downstream;
    if ($strand eq "-") {
        my $from = $last_base - $window;
        $from = 1 if $from < 1;
        return undef if $from >= $last_base;
        $downstream = genome_bases($chr, $from, $last_base - 1, "-");
    } else {
        my $to = $last_base + $window;
        $to = $seq_len{$chr} if defined $seq_len{$chr} && $to > $seq_len{$chr};
        return undef if $to <= $last_base;
        $downstream = genome_bases($chr, $last_base + 1, $to, "+");
    }
    for (my $walked = 3; $walked <= length $downstream; $walked += 3) {
        return $walked if substr($downstream, $walked - 3, 3) =~ /^(?:TAA|TAG|TGA)$/;
    }
    return undef;
}
# does chr:from-to on the gene's strand hold CDS of a gene outside this merge (and not absorbed by it)?
sub stretch_in_other_cds {
    my ($g, $from, $to) = @_;
    my $key = "$g->{chr}:$g->{strand}";
    my @stretch = ([$from, $to]);
    for my $other (@{ $others_on{$key} // [] }) {
        next if ($absorbed_by{$other} // "") eq $g->{id};
        my $info = $other_info{$other};
        next if $info->{end} < $from || $info->{start} > $to;
        for my $tx (@{ $other_txs{$other} // [] }) {
            return 1 if segments_overlap(\@stretch, $other_tx_cds{$tx} // []);
        }
    }
    for my $other_mender (@{ $menders_on{$key} // [] }) {
        next if $other_mender eq $g->{id};
        my $info = $gene_info{$other_mender};
        next if $info->{end} < $from || $info->{start} > $to;
        my @other_cds = placeholder_cds($other_mender);
        return 1 if segments_overlap(\@stretch, \@other_cds);
    }
    return 0;
}

# Align one reference protein to the region and judge the Rank=1 alignment.
# Returns { ref, result, reason, prot_len, prot_cov, identity, positive, fs, st, gcds, covered, stop }.
sub try_reference {
    my ($g, $ref, $region_fa, $r_start, $region, $own) = @_;
    my %try = (ref => $ref, prot_len => length $ref_seq{$ref});
    my $prot_fa = "$scratch/mp_prot.$$.fa";
    open my $pf, ">", $prot_fa or die "cant write $prot_fa: $!\n";
    print $pf ">$ref\n$ref_seq{$ref}\n";
    close $pf;
    my $err_file = "$scratch/mp_err.$$.txt";
    my @out = `$miniprot_bin --gff -t$threads $region_fa $prot_fa 2>$err_file`;
    my $status = $?;
    unlink $prot_fa;
    if ($status != 0) {
        # a failed run (not found, killed, out of memory) is not "no alignment"
        my $message = "";
        if (open my $ef, "<", $err_file) { local $/; $message = <$ef> // ""; close $ef }
        $message =~ s/\s+$//;
        die "miniprot failed on $ref vs $region (exit " . ($status >> 8) . ", signal " . ($status & 127) . ")"
            . ($message ne "" ? ":\n$message" : "") . "\n";
    }
    unlink $err_file;

    # the Rank=1 alignment: its PAF line (frameshifts, stops), mRNA and CDS lines
    my ($paf, $mrna, @cds, $mp_id);
    for my $line (@out) {
        chomp $line;
        if ($line =~ /^##PAF\t/ && !defined $paf) { $paf = $line; next }
        my @f = split /\t/, $line;
        next unless @f >= 9;
        if ($f[2] eq "mRNA" && !defined $mrna && $f[8] =~ /Rank=1\b/) { $mrna = \@f; ($mp_id) = $f[8] =~ /ID=([^;]+)/; next }
        next unless defined $mp_id && $f[8] =~ /Parent=\Q$mp_id\E(?:;|$)/;
        push @cds, \@f if $f[2] eq "CDS";
        $try{stop} = 1 if $f[2] eq "stop_codon";
    }
    unless ($mrna && @cds) {
        @try{qw(result reason)} = ("NOT_SUPPORTED", "no_alignment");
        return \%try;
    }
    my ($t_start, $t_end) = $mrna->[8] =~ /Target=\S+ (\d+) (\d+)/;
    ($try{identity}) = $mrna->[8] =~ /Identity=([\d.]+)/;
    ($try{positive}) = $mrna->[8] =~ /Positive=([\d.]+)/;
    ($try{fs}) = ($paf // "") =~ /\tfs:i:(\d+)/;
    ($try{st}) = ($paf // "") =~ /\tst:i:(\d+)/;
    $try{fs} //= 0;
    $try{st} //= 0;
    $try{prot_cov} = ($t_end - $t_start + 1) / $try{prot_len};

    # to genome coordinates: [start, end, strand, phase]
    my $shift = $r_start - 1;
    my @gcds;
    for my $c (@cds) { push @gcds, [ $c->[3] + $shift, $c->[4] + $shift, $c->[6], $c->[7] ] }
    $try{gcds} = \@gcds;

    $try{strand} = $mrna->[6];
    # an own transcript's ORF aligned as protein keeps the own-transcript identity rule
    $try{min_identity} = $own ? $min_transcript_identity : $min_identity;
    $try{evidence} = $own ? "own_transcript_orf" : "protein";
    return judge(\%try, $g, $ref);
}

# Judge one candidate model (from a protein or from an own transcript): the checks that do
# not depend on how it was aligned. Sets result and reason, and the neighbours to absorb.
sub judge {
    my ($try, $g, $ref) = @_;
    # the alignment must be on the merged gene's strand
    my @gcds = @{ $try->{gcds} };
    my $wrong_strand = $try->{strand} ne $g->{strand} ? 1 : 0;

    # every source gene must share coding sequence with the model: the model's CDS overlaps
    # a CDS segment of one of the source's transcripts (the source's span when its CDS is
    # unknown). An exon placed in a source's intron or UTR does not cover it.
    my @sources = @{ $g->{sources} };
    my ($covered, $n_known) = (0, 0);
    my @covered_sources;
    for my $sg (@sources) {
        my $span = $source_span{$sg} or next;
        $n_known++;
        my @segments;
        for my $source_tx (@{ $source_txs{$sg} // [] }) { push @segments, @{ $source_tx->{cds} } }
        @segments = ($span) unless @segments;
        my $shares = 0;
        for my $c (@gcds) {
            for my $segment (@segments) {
                if ($c->[0] <= $segment->[1] && $c->[1] >= $segment->[0]) { $shares = 1; last }
            }
            last if $shares;
        }
        $covered++ if $shares;
        push @covered_sources, $sg if $shares;
    }
    $try->{covered} = $covered;
    $try->{covered_sources} = \@covered_sources;

    # every source gene must keep most of its own CDS in the model
    my @cut_down;
    for my $sg (@sources) {
        my $longest = $source_txs{$sg} ? $source_txs{$sg}[0] : undef;
        next unless $longest && $longest->{len} > 0;
        my $kept = shared_bases($longest->{cds}, \@gcds) / $longest->{len};
        push @cut_down, sprintf("keeps_%.2f_of_%s", $kept, $sg) if $kept > 0 && $kept < $min_piece_kept;
    }

    # same-strand genes outside the merge that the model's CDS runs into: one more piece of
    # this gene (absorbed), or a gene of its own (the model is wrong)
    my (@absorb, @blocked);
    unless ($wrong_strand) {
        my ($model_start, $model_end);
        for my $c (@gcds) {
            $model_start = $c->[0] if !defined $model_start || $c->[0] < $model_start;
            $model_end   = $c->[1] if !defined $model_end   || $c->[1] > $model_end;
        }
        my $model_positions;
        my $key = "$g->{chr}:$g->{strand}";
        for my $other_mender (@{ $menders_on{$key} // [] }) {
            next if $other_mender eq $g->{id};
            my $info = $gene_info{$other_mender};
            next if $info->{end} < $model_start || $info->{start} > $model_end;
            my @other_cds = placeholder_cds($other_mender);
            push @blocked, "overlaps_merged_gene:$other_mender" if segments_overlap(\@gcds, \@other_cds);
        }
        for my $other (@{ $others_on{$key} // [] }) {
            my $info = $other_info{$other};
            next if $info->{end} < $model_start || $info->{start} > $model_end;
            my @other_cds;
            for my $tx (@{ $other_txs{$other} // [] }) { push @other_cds, @{ $other_tx_cds{$tx} // [] } }
            next unless segments_overlap(\@gcds, \@other_cds);
            if ($absorbed_by{$other}) {
                push @blocked, "overlaps_absorbed_gene:$other";
            } elsif (!defined $diamond) {
                push @blocked, "overlaps_other_gene:$other";
            } elsif ($gene_refs{$other} && $gene_refs{$other}{$ref}) {
                push @absorb, $other;   # it hits this reference: a piece of the same gene
            } elsif (!$gene_refs{$other}) {
                # no hit to anything: absorbed when the model reads it in its own frame
                unless ($model_positions) {
                    my @ordered = transcription_order($g->{strand}, @gcds);
                    my @model_segments;
                    for my $c (@ordered) { push @model_segments, [$c->[0], $c->[1]] }
                    $model_positions = codon_positions(\@model_segments, $g->{strand}, ($ordered[0][3] =~ /^[012]$/ ? $ordered[0][3] : 0));
                }
                my $longest = longest_other_tx($other);
                my $fraction = defined $longest ? in_frame_fraction($model_positions, $other_tx_cds{$longest}, $g->{strand}) : 0;
                my $longest_length = defined $longest ? cds_length(@{ $other_tx_cds{$longest} }) : 0;
                my $inside = $longest_length ? shared_bases($other_tx_cds{$longest}, \@gcds) / $longest_length : 0;
                if ($fraction >= $min_in_frame || $inside >= $min_inside) { push @absorb, $other }
                else { push @blocked, "overlaps_other_gene:$other" }
            } else {
                push @blocked, "overlaps_other_gene:$other";   # it hits other references, not this one
            }
        }
    }
    $try->{absorb} = \@absorb;

    my @why;
    push @why, sprintf("protein_cov_%.2f", $try->{prot_cov}) if $try->{prot_cov} < $min_prot_cov;
    push @why, sprintf("identity_%.2f", $try->{identity}) if defined $try->{identity} && $try->{identity} < $try->{min_identity};
    push @why, "frameshift" if $try->{fs} > 0;
    push @why, "inframe_stop" if $try->{st} > 0;
    push @why, "opposite_strand" if $wrong_strand;
    push @why, "covers_${covered}_of_" . scalar(@sources) . "_sources" if $n_known == @sources && $covered < @sources;
    push @why, "source_spans_unknown" if $n_known < @sources;
    push @why, @{ $try->{extra_why} // [] }, @cut_down, @blocked;
    # the model's one fault is that it leaves some pieces out (see "Part of a chain")
    $try->{only_uncovered} = (@why == 1 && $why[0] =~ /^covers_\d+_of_\d+_sources$/) ? 1 : 0;
    @{$try}{qw(result reason)} = @why ? ("NOT_SUPPORTED", join(",", @why)) : ("SUPPORTED", ".");
    return $try;
}

# Align one of the species' own transcripts (nucleotides, spliced, minimap2) to the region and
# build the model from it: the transcript's exons, with its ORF as the CDS. The ORF must align
# at >= --min_transcript_identity (identical bases over the ORF's alignment columns: UTRs and
# a chimeric tail of an assembled transcript do not count), over its whole length
# (orf_partly_aligned otherwise), and the CDS it gives must read in the GENOME from ATG to stop with no stop in
# between (orf_broken_in_genome otherwise). The test is on the genome's own bases, so an
# insertion or deletion between transcript and genome inside the ORF is accepted when the
# genome still reads cleanly (a codon more or less, or an error in the transcript); the gene
# then carries transcript_orf_indel=yes.
# Returns the same hash as try_reference, plus tx_exons and transcript.
sub try_transcript {
    my ($g, $ref, $region_fa, $r_start, $region, $region_seq) = @_;
    my $orf = $own_orf{$ref};
    my %try = (ref => $ref, prot_len => $orf->{aa}, fs => 0, st => 0, stop => 1, evidence => "own_transcript",
               min_identity => $min_transcript_identity, transcript => $orf->{transcript});
    my $dna = $transcript_seq{ $orf->{transcript} };
    unless (defined $dna && $dna ne "") {
        @try{qw(result reason)} = ("NOT_SUPPORTED", "transcript_not_in_fasta");
        return \%try;
    }
    # the transcript with its ORF on the forward strand; the ORF as [from, to), stop codon included
    my ($orf_from, $orf_to) = ($orf->{start} - 1, $orf->{end});
    if ($orf->{strand} eq "-") {
        ($orf_from, $orf_to) = (length($dna) - $orf->{end}, length($dna) - $orf->{start} + 1);
        $dna = revcomp_dna($dna);
    }
    my $query_fa = "$scratch/mp_tx.$$.fa";
    open my $qf, ">", $query_fa or die "cant write $query_fa: $!\n";
    print $qf ">query\n$dna\n";
    close $qf;
    my $err_file = "$scratch/mp_err.$$.txt";
    my @out = `$minimap2_bin -x splice -c --eqx --secondary=no -t $threads $region_fa $query_fa 2>$err_file`;
    my $status = $?;
    unlink $query_fa;
    if ($status != 0) {
        my $message = "";
        if (open my $ef, "<", $err_file) { local $/; $message = <$ef> // ""; close $ef }
        $message =~ s/\s+$//;
        die "minimap2 failed on $orf->{transcript} vs $region (exit " . ($status >> 8) . ", signal " . ($status & 127) . ")"
            . ($message ne "" ? ":\n$message" : "") . "\n";
    }
    unlink $err_file;

    # the alignment with the most matching bases
    my @best;
    for my $line (@out) {
        chomp $line;
        my @f = split /\t/, $line;
        next unless @f >= 12;
        @best = @f if !@best || $f[9] > $best[9];
    }
    my ($cigar) = join("\t", @best) =~ /\tcg:Z:(\S+)/;
    unless (@best && defined $cigar) {
        @try{qw(result reason)} = ("NOT_SUPPORTED", "no_alignment");
        return \%try;
    }
    my ($query_start, $query_end, $strand, $target_start, $matches, $block_length) = @best[2, 3, 4, 7, 9, 10];
    $try{strand}   = $strand;

    # walk the alignment: target blocks of the exons, and of the ORF's bases
    my (@exon_blocks, @cds_blocks);   # [from, to) on the region, 0-based
    my ($orf_aligned, $orf_indel) = (0, 0);
    my ($orf_identical, $orf_columns) = (0, 0);   # identity over the ORF: identical bases / alignment columns
    my $target = $target_start;
    my $query  = $strand eq "+" ? $query_start : $query_end;   # on -, the query is read from its end downwards
    my $exon_open;
    while ($cigar =~ /(\d+)([MIDNSH=X])/g) {
        my ($length, $op) = ($1, $2);
        next if $op eq "S" || $op eq "H";
        if ($op eq "M" || $op eq "=" || $op eq "X") {
            my ($q_from, $q_to) = $strand eq "+" ? ($query, $query + $length) : ($query - $length, $query);
            my $from = $q_from > $orf_from ? $q_from : $orf_from;
            my $to   = $q_to   < $orf_to   ? $q_to   : $orf_to;
            if ($to > $from) {
                my ($t_from, $t_to) = $strand eq "+" ? ($target + ($from - $q_from), $target + ($to - $q_from))
                                                     : ($target + ($q_to - $to),     $target + ($q_to - $from));
                if (@cds_blocks && $cds_blocks[-1][1] == $t_from) { $cds_blocks[-1][1] = $t_to }
                else { push @cds_blocks, [$t_from, $t_to] }
                $orf_aligned += $to - $from;
                $orf_columns += $to - $from;
                $orf_identical += $to - $from if $op eq "=";
            }
            $exon_open //= $target;
            $target += $length;
            $query = $strand eq "+" ? $query + $length : $query - $length;
        } elsif ($op eq "I") {
            my ($q_from, $q_to) = $strand eq "+" ? ($query, $query + $length) : ($query - $length, $query);
            if ($q_to > $orf_from && $q_from < $orf_to) {
                # transcript bases the genome lacks: counted as placed, nothing added to the CDS
                $orf_indel = 1;
                my $from = $q_from > $orf_from ? $q_from : $orf_from;
                my $to   = $q_to   < $orf_to   ? $q_to   : $orf_to;
                $orf_aligned += $to - $from;
                $orf_columns += $to - $from;
            }
            $query = $strand eq "+" ? $query + $length : $query - $length;
        } elsif ($op eq "D") {
            if ($query > $orf_from && $query < $orf_to) {
                # genome bases the transcript lacks, inside the ORF: part of the genome's CDS
                $orf_indel = 1;
                $cds_blocks[-1][1] = $target + $length if @cds_blocks && $cds_blocks[-1][1] == $target;
                $orf_columns += $length;
            }
            $exon_open //= $target;
            $target += $length;
        } elsif ($op eq "N") {
            push @exon_blocks, [$exon_open, $target] if defined $exon_open;
            $exon_open = undef;
            $target += $length;
        }
    }
    push @exon_blocks, [$exon_open, $target] if defined $exon_open;
    $try{prot_cov} = $orf_aligned / ($orf_to - $orf_from);
    $try{identity} = sprintf("%.4f", $orf_columns ? $orf_identical / $orf_columns : 0);
    $try{positive} = $try{identity};

    # to genome coordinates (1-based, inclusive): [start, end, strand, phase]
    my @gcds;
    for my $block (@cds_blocks) { push @gcds, [ $r_start + $block->[0], $r_start + $block->[1] - 1, $strand, 0 ] }
    $try{gcds} = \@gcds;
    my @tx_exons;
    for my $block (@exon_blocks) { push @tx_exons, [ $r_start + $block->[0], $r_start + $block->[1] - 1 ] }
    $try{tx_exons} = \@tx_exons;
    unless (@gcds) {
        @try{qw(result reason)} = ("NOT_SUPPORTED", "orf_not_aligned");
        return \%try;
    }

    my @extra;
    if ($orf_aligned < $orf_to - $orf_from) {
        push @extra, "orf_partly_aligned";
    } else {
        # the CDS as the genome has it, 5' to 3'
        my $coding = "";
        for my $block (@cds_blocks) { $coding .= substr($region_seq, $block->[0], $block->[1] - $block->[0]) }
        $coding = revcomp_dna($coding) if $strand eq "-";
        my $protein = translate_dna($coding);
        my $clean = length($coding) % 3 == 0 && $protein =~ /^M[^*]*\*$/;
        push @extra, "orf_broken_in_genome" unless $clean;
        $try{orf_indel} = 1 if $orf_indel && $clean;
    }
    $try{extra_why} = \@extra;
    return judge(\%try, $g, $ref);
}

open my $rep, ">", $report or die "cant write $report: $!\n";
print $rep join("\t", qw(new_gene_id merge_id rebuild_ref region prot_len prot_cov identity positive frameshifts stops
                         n_cds sources_covered result reason ref_rank refs_tried rebuild_ref_desc refs_failed absorbed evidence dropped_pieces)), "\n";

my %new_block;   # gid -> [lines] for SUPPORTED genes (replacing the placeholder transcripts)
my %gene_attr;   # gid -> attribute string to append
my ($n_sup, $n_not, $n_sup_later, $n_utr5, $n_utr3, $n_iso_genes, $n_iso_dropped, $n_absorbed, $n_from_transcript, $n_subchain, $n_start_walk, $n_stop_walk) = (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0);
mkdir $scratch unless -d $scratch;

for my $item (@order) {
    next unless $item->[0] eq "mender";
    my $gid = $item->[1];
    my $g = $gene_info{$gid};
    $g->{id} = $gid;
    my @refs;
    for my $ref (@{ $candidates{ $g->{merge_id} // "" } // [] }) {
        push @refs, $ref if defined $ref_seq{$ref} && $ref_seq{$ref} ne "";
    }
    unless (@refs) {
        my $listed = $candidates{ $g->{merge_id} // "" } // [];
        print $rep join("\t", $gid, $g->{merge_id} // ".", $listed->[0] // ".", (".") x 9,
                        "NOT_SUPPORTED", "no_reference_protein", ".", 0, ".", ".", ".", ".", "."), "\n";
        $gene_attr{$gid} = ";miniprot_support=NOT_SUPPORTED:no_reference_protein";
        $n_not++;
        next;
    }
    my $r_start = $g->{start} - $flank;  $r_start = 1 if $r_start < 1;
    my $r_end   = $g->{end} + $flank;    $r_end = $seq_len{$g->{chr}} if $r_end > ($seq_len{$g->{chr}} // $r_end);
    my $region  = "$g->{chr}:$r_start-$r_end";
    my $region_fa = "$scratch/mp_region.$$.fa";
    system("$samtools_bin faidx $genome_fa '$region' > $region_fa") == 0 or die "samtools faidx $region failed\n";
    my $region_seq = "";   # the region's bases, for reading an own transcript's CDS in the genome
    if (%own_orf) {
        open my $region_in, "<", $region_fa or die "cant open $region_fa: $!\n";
        my $region_header = <$region_in>;
        while (my $line = <$region_in>) { chomp $line; $region_seq .= uc $line }
        close $region_in;
    }

    # candidates in rank order; the first SUPPORTED one is used, else the best-ranked is reported
    my ($chosen, $first, $rank, $tried) = (undef, undef, 0, 0);
    my @failed;   # "reference=reason" of every candidate tried that did not support the merge
    my @tries;
    for my $i (0 .. $#refs) {
        my $try;
        if ($own_orf{ $refs[$i] }) {
            $try = try_transcript($g, $refs[$i], $region_fa, $r_start, $region, $region_seq);
            # The transcript did not align as a whole (a short terminal exon, a gap in the
            # assembly, a transcript reaching past the region): its ORF's protein is tried with
            # miniprot, under the same identity rule. The model is then the CDS alone.
            if ($try->{result} ne "SUPPORTED" && $try->{reason} =~ /^(?:no_alignment|orf_not_aligned|transcript_not_in_fasta)$|orf_partly_aligned/) {
                my $nucleotide_reason = $try->{reason};
                $try = try_reference($g, $refs[$i], $region_fa, $r_start, $region, 1);
                $try->{reason} = "transcript:$nucleotide_reason;orf_protein:$try->{reason}" if $try->{result} ne "SUPPORTED";
            }
        } else {
            $try = try_reference($g, $refs[$i], $region_fa, $r_start, $region);
        }
        $tried++;
        $first //= $try;
        if ($try->{result} eq "SUPPORTED") { ($chosen, $rank) = ($try, $i + 1); last }
        push @failed, "$refs[$i]=$try->{reason}";
        push @tries, $try;
    }
    unlink $region_fa;

    # Part of a chain: no reference supports the whole merge, but a model's one fault is that it
    # leaves pieces out, and the two or more it covers are next to each other in the chain
    my @dropped;
    if (!$chosen && @{ $g->{sources} } >= 3) {
        my @in_order = sort by_source_start @{ $g->{sources} };
        for my $i (0 .. $#tries) {
            my $try = $tries[$i];
            next unless $try->{only_uncovered} && @{ $try->{covered_sources} } >= 2;
            my %is_covered;
            for my $source (@{ $try->{covered_sources} }) { $is_covered{$source} = 1 }
            my @positions;
            for my $position (0 .. $#in_order) { push @positions, $position if $is_covered{ $in_order[$position] } }
            next unless $positions[-1] - $positions[0] + 1 == @positions;   # next to each other
            for my $source (@in_order) { push @dropped, $source unless $is_covered{$source} }
            ($chosen, $rank) = ($try, $i + 1);
            @{$try}{qw(result reason)} = ("SUPPORTED", ".");
            $try->{covered} = scalar @positions;
            $g->{sources} = [ @in_order[@positions] ];
            $g->{dropped} = [@dropped];
            splice @failed, $i, 1;
            $n_subchain++;
            last;
        }
    }
    my $use = $chosen // $first;
    $rank = 1 unless $chosen;

    my ($result, $reason) = @{$use}{qw(result reason)};
    my @row = ($gid, $g->{merge_id} // ".", $use->{ref}, $region, $use->{prot_len});
    if ($use->{gcds}) {
        push @row, sprintf("%.3f", $use->{prot_cov}), $use->{identity} // ".", $use->{positive} // ".",
                   $use->{fs}, $use->{st}, scalar(@{ $use->{gcds} }), "$use->{covered}/" . scalar(@{ $g->{sources} });
    } else {
        push @row, (".") x 7;
    }
    my @absorbed = $chosen ? @{ $chosen->{absorb} // [] } : ();
    shift @failed unless $chosen;   # NOT_SUPPORTED: the first candidate's reason is the row's own reason
    print $rep join("\t", @row, $result, $reason, $rank, $tried, $ref_desc{ $use->{ref} } // ".",
                    (@failed ? join("|", @failed) : "."), (@absorbed ? join(",", @absorbed) : "."),
                    ($chosen ? $chosen->{evidence} : "."), (@dropped ? join(",", @dropped) : ".")), "\n";

    my $attrs = ";miniprot_support=$result" . ($reason ne "." ? ":$reason" : "")
              . ";miniprot_ref=$use->{ref};miniprot_ref_rank=$rank;miniprot_refs_tried=$tried";
    $attrs .= sprintf(";miniprot_prot_cov=%.3f;miniprot_identity=%s;miniprot_positive=%s",
                      $use->{prot_cov}, $use->{identity} // ".", $use->{positive} // ".") if $use->{gcds};
    $gene_attr{$gid} = $attrs;
    unless ($chosen) { $n_not++; next }
    $n_sup++;
    $n_sup_later++ if $rank > 1;

    # the rebuilt transcript, in transcription order: [start, end, phase]
    my $strand = $g->{strand};
    my @tx;
    for my $c (transcription_order($strand, @{ $use->{gcds} })) {
        push @tx, [$c->[0], $c->[1], ($c->[3] =~ /^[012]$/ ? $c->[3] : 0)];
    }
    my @sources = @{ $g->{sources} };

    # neighbouring genes taken into the merge: sources from here on (end pieces for the start
    # and stop codon and the UTRs; merged_from; given back with the others if the merge fails)
    for my $other (@absorbed) {
        $absorbed_by{$other} = $gid;
        $source_span{$other} = [ $other_info{$other}{start}, $other_info{$other}{end} ];
        for my $tx (sort @{ $other_txs{$other} // [] }) {
            $tx_gene{$tx} = $other;
            push @{ $transcripts_of{$other} }, $tx;
            next unless $other_tx_cds{$tx};
            push @{ $source_txs{$other} }, { len => cds_length(@{ $other_tx_cds{$tx} }), cds => $other_tx_cds{$tx},
                                             exons => $other_tx_exons{$tx} // [], tx => $tx };
        }
        @{ $source_txs{$other} } = sort by_cds_length_desc @{ $source_txs{$other} } if $source_txs{$other};
        push @sources, $other;
    }
    $g->{absorbed} = [@absorbed];
    $n_absorbed += @absorbed;

    # Start codon. miniprot's model begins where the reference alignment begins, which is
    # not a start codon when the N-terminus is poorly conserved. The 5'-most source fragment
    # was called with its own start codon: when miniprot's first coding base lies inside one
    # of that fragment's CDS segments, in the fragment's reading frame, the fragment's CDS
    # upstream of that point (from its ATG) completes the model.
    my $start_note = "incomplete";
    my $first_codon = $tx[0][2] == 0 && $tx[0][1] - $tx[0][0] >= 2 ? first_codon_of($g->{chr}, $tx[0], $strand) : "";
    my $five = end_source("5prime", $strand, @sources);
    if ($first_codon eq "ATG") {
        $start_note = "present";
    } elsif ($five) {
        # the fragment's transcripts, longest CDS first; the first that fits completes it
        for my $cand (@{ $source_txs{$five} }) {
            my @fcds = transcription_order($strand, @{ $cand->{cds} });
            next unless $fcds[0][2] == 0 && first_codon_of($g->{chr}, $fcds[0], $strand) eq "ATG";
            # miniprot's first coding base (after its phase), and the fragment segment holding it
            my $mp_first = $strand eq "-" ? $tx[0][1] - $tx[0][2] : $tx[0][0] + $tx[0][2];
            my $k = segment_holding($mp_first, \@fcds);
            next unless defined $k;
            my $offset = 0;   # fragment coding bases before miniprot's first coding base
            for my $i (0 .. $k - 1) { $offset += $fcds[$i][1] - $fcds[$i][0] + 1 }
            $offset += $strand eq "-" ? $fcds[$k][1] - $mp_first : $mp_first - $fcds[$k][0];
            next unless $offset > 0 && $offset % 3 == 0;
            my @head = @fcds[0 .. $k - 1];
            my $joined = $strand eq "-" ? [$tx[0][0], $fcds[$k][1], 0] : [$fcds[$k][0], $tx[0][1], 0];
            @tx = (@head, $joined, @tx[1 .. $#tx]);
            $start_note = "from_fragment:$cand->{tx}";
            last;
        }
    }
    # still no start codon (a protein-built model): the nearest in-frame ATG upstream, in
    # continuous sequence, before any stop
    if ($start_note eq "incomplete" && !$use->{tx_exons}) {
        my $first_base = $strand eq "-" ? $tx[0][1] - $tx[0][2] : $tx[0][0] + $tx[0][2];
        my $walked = walk_to_start($g->{chr}, $first_base, $strand);
        if (defined $walked) {
            my ($from, $to) = $strand eq "-" ? ($first_base + 1, $first_base + $walked) : ($first_base - $walked, $first_base - 1);
            unless (stretch_in_other_cds($g, $from, $to)) {
                if ($strand eq "-") { $tx[0][1] = $to } else { $tx[0][0] = $from }
                $tx[0][2] = 0;
                $start_note = "extended_upstream:${walked}nt";
                $n_start_walk++;
            }
        }
    }
    set_phases(\@tx, $start_note eq "incomplete" ? $tx[0][2] : 0);

    # Stop codon, the same way at the 3' end: when miniprot's model ends without a stop codon
    # (the reference's C-terminus is not conserved), the 3'-most source fragment was called
    # with its own stop. When miniprot's last coding base lies inside one of that fragment's
    # CDS segments, at the end of a codon in the fragment's reading frame, and the fragment
    # ends in a stop codon, the fragment's CDS from there on completes the model. Otherwise
    # the model is kept as it is, marked stop_codon=absent -- never extended into genome
    # sequence no annotation covered, where the first stop found is usually the wrong one.
    my $end_note = $use->{stop} ? "present" : "absent";
    my $three = end_source("3prime", $strand, @sources);
    if (!$use->{stop} && $three) {
        my $model_coding = -$tx[0][2];
        for my $seg (@tx) { $model_coding += $seg->[1] - $seg->[0] + 1 }
        # the fragment's transcripts, longest CDS first; the first that fits completes it
        for my $cand ($model_coding % 3 == 0 ? @{ $source_txs{$three} } : ()) {
            my @fcds = transcription_order($strand, @{ $cand->{cds} });
            next unless last_codon_of($g->{chr}, $fcds[-1], $strand) =~ /^(?:TAA|TAG|TGA)$/;
            my $mp_last = $strand eq "-" ? $tx[-1][0] : $tx[-1][1];
            my $k = segment_holding($mp_last, \@fcds);
            next unless defined $k;
            my $offset = -$fcds[0][2];   # fragment coding bases up to and including miniprot's last base
            for my $i (0 .. $k - 1) { $offset += $fcds[$i][1] - $fcds[$i][0] + 1 }
            $offset += $strand eq "-" ? $fcds[$k][1] - $mp_last + 1 : $mp_last - $fcds[$k][0] + 1;
            my $at_segment_end = $strand eq "-" ? $mp_last == $fcds[$k][0] : $mp_last == $fcds[$k][1];
            next unless $offset > 0 && $offset % 3 == 0 && !($at_segment_end && $k == $#fcds);
            if ($strand eq "-") { $tx[-1][0] = $fcds[$k][0] } else { $tx[-1][1] = $fcds[$k][1] }
            push @tx, @fcds[$k + 1 .. $#fcds];
            $end_note = "from_fragment:$cand->{tx}";
            set_phases(\@tx, $tx[0][2]);
            last;
        }
    }
    # still no stop codon: the first in-frame stop downstream, in continuous sequence
    if ($end_note eq "absent" && !$use->{tx_exons}) {
        my $model_coding = -$tx[0][2];
        for my $seg (@tx) { $model_coding += $seg->[1] - $seg->[0] + 1 }
        my $last_base = $strand eq "-" ? $tx[-1][0] : $tx[-1][1];
        my $walked = $model_coding % 3 == 0 ? walk_to_stop($g->{chr}, $last_base, $strand) : undef;
        if (defined $walked) {
            my ($from, $to) = $strand eq "-" ? ($last_base - $walked, $last_base - 1) : ($last_base + 1, $last_base + $walked);
            unless (stretch_in_other_cds($g, $from, $to)) {
                if ($strand eq "-") { $tx[-1][0] = $from } else { $tx[-1][1] = $to }
                $end_note = "extended_downstream:${walked}nt";
                $n_stop_walk++;
            }
        }
    }
    # UTRs from the source genes, only where the rebuilt CDS starts (ends) exactly where the
    # 5' (3') source gene's CDS does
    my @exons;
    for my $c (@tx) { push @exons, [$c->[0], $c->[1]] }
    my %utr_note = (5 => "none", 3 => "none");
    for my $which ("5prime", "3prime") {
        my $source = ($which eq "5prime" ? $five : $three) // next;
        my $is5   = $which eq "5prime";
        my $low   = ($is5 == ($strand ne "-"));   # this end is the lower genome coordinate
        my $model_end = $is5 ? ($low ? $tx[0][0] : $tx[0][1]) : ($low ? $tx[-1][0] : $tx[-1][1]);
        # the fragment's transcripts, longest CDS first: the first one whose CDS ends here and
        # that has a UTR there
        for my $cand (@{ $source_txs{$source} }) {
            my @scds = transcription_order($strand, @{ $cand->{cds} });
            my $source_end = $is5 ? ($low ? $scds[0][0] : $scds[0][1]) : ($low ? $scds[-1][0] : $scds[-1][1]);
            next unless $model_end == $source_end;
            my ($extend, @whole) = source_utr($which, $strand, $source_end, $cand->{exons});
            next unless defined $extend || @whole;
            my $terminal = $is5 ? $exons[0] : $exons[-1];
            $terminal->[$low ? 0 : 1] = $extend if defined $extend;
            if ($is5) { unshift @exons, @whole } else { push @exons, @whole }
            $utr_note{ $is5 ? 5 : 3 } = "from_fragment:$cand->{tx}";
            last;
        }
    }
    # a model built from an own transcript has that transcript's exons: its UTRs are the
    # parts of them outside the ORF
    if ($use->{tx_exons}) {
        @exons = transcription_order($strand, @{ $use->{tx_exons} });
        my ($cds_low, $cds_high);
        for my $c (@tx) {
            $cds_low  = $c->[0] if !defined $cds_low  || $c->[0] < $cds_low;
            $cds_high = $c->[1] if !defined $cds_high || $c->[1] > $cds_high;
        }
        my ($has_low, $has_high) = (0, 0);
        for my $exon (@exons) { $has_low = 1 if $exon->[0] < $cds_low; $has_high = 1 if $exon->[1] > $cds_high }
        my ($has5, $has3) = $strand eq "-" ? ($has_high, $has_low) : ($has_low, $has_high);
        %utr_note = (5 => ($has5 ? "from_transcript:$use->{transcript}" : "none"),
                     3 => ($has3 ? "from_transcript:$use->{transcript}" : "none"));
    }
    $n_utr5++ if $utr_note{5} ne "none";
    $n_utr3++ if $utr_note{3} ne "none";
    # UTR features: the parts of exons outside the CDS span
    my @cds_sorted = sort by_start_ascending @tx;
    my ($cds_lo, $cds_hi) = ($cds_sorted[0][0], $cds_sorted[-1][1]);
    my @utrs;   # [type, start, end]
    my ($low_type, $high_type) = $strand eq "-" ? ("three_prime_UTR", "five_prime_UTR") : ("five_prime_UTR", "three_prime_UTR");
    for my $exon (sort by_start_ascending @exons) {
        push @utrs, [$low_type,  $exon->[0], ($exon->[1] < $cds_lo ? $exon->[1] : $cds_lo - 1)] if $exon->[0] < $cds_lo;
        push @utrs, [$high_type, ($exon->[0] > $cds_hi ? $exon->[0] : $cds_hi + 1), $exon->[1]] if $exon->[1] > $cds_hi;
    }

    $attrs .= ";start_codon=$start_note;stop_codon=$end_note;utr5=$utr_note{5};utr3=$utr_note{3}";
    $attrs .= ";rebuild_evidence=$use->{evidence}";
    my ($has_start, $has_stop) = ($start_note ne "incomplete", $end_note ne "absent");
    $attrs .= ";completeness=" . ($has_start && $has_stop ? "complete" : $has_start ? "3prime_partial" : $has_stop ? "5prime_partial" : "partial");
    $attrs .= ";dropped_pieces=" . join(",", @dropped) if @dropped;
    $attrs .= ";transcript_orf_indel=yes" if $use->{orf_indel};
    my $model_source = $use->{tx_exons} ? "transcript" : "miniprot";
    $n_from_transcript++ if $use->{tx_exons};

    # isoforms: one rebuilt transcript replaces the placeholder's cross-product; record the
    # source transcripts it does not draw on
    my $n_placeholder = 0;
    for my $line (@{ $block{$gid} // [] }) { $n_placeholder++ if $line =~ /\tmRNA\t/ }
    my %used;
    for my $note ($start_note, $end_note, $utr_note{5}, $utr_note{3}) { $used{$1} = 1 if $note =~ /^from_fragment:(.+)$/ }
    my (@multi, @not_used);
    for my $source (@sources) {
        my @source_tx = sort @{ $transcripts_of{$source} // [] };
        next unless @source_tx > 1;
        push @multi, "$source:" . scalar(@source_tx);
        for my $source_tx (@source_tx) { push @not_used, $source_tx unless $used{$source_tx} }
    }
    if (@multi) {
        $attrs .= ";placeholder_transcripts=$n_placeholder;source_isoforms=" . join(",", @multi)
                . ";isoforms_not_used=" . (@not_used ? join(",", @not_used) : "none");
        $n_iso_genes++;
        $n_iso_dropped += @not_used;
    }
    $gene_attr{$gid} = $attrs;
    my @sorted = sort by_start_ascending @exons;
    my ($m_start, $m_end) = ($sorted[0][0], $sorted[-1][1]);
    my $old_tid;
    for my $line (@{ $block{$gid} // [] }) {
        if ($line =~ /\tmRNA\t.*ID=([^;]+)/) { $old_tid = $1; last }
    }
    my $tid = $old_tid // "$gid.t1";
    my @lines = (join("\t", $g->{chr}, "Mender", "mRNA", $m_start, $m_end, ".", $strand, ".",
                      "ID=$tid;Parent=$gid;Name=$tid;merge_source=Mender;merge_id=$g->{merge_id};model_source=$model_source$attrs"));
    my $n = 0;
    for my $exon (@exons) {
        $n++;
        push @lines, join("\t", $g->{chr}, "Mender", "exon", $exon->[0], $exon->[1], ".", $strand, ".", "ID=$tid.exon.$n;Parent=$tid");
    }
    $n = 0;
    for my $c (@tx) {
        $n++;
        push @lines, join("\t", $g->{chr}, "Mender", "CDS", $c->[0], $c->[1], ".", $strand, $c->[2], "ID=$tid.CDS.$n;Parent=$tid");
    }
    my %n_type;
    for my $utr (@utrs) {
        my ($type, $u_start, $u_end) = @$utr;
        $n_type{$type}++;
        push @lines, join("\t", $g->{chr}, "Mender", $type, $u_start, $u_end, ".", $strand, ".", "ID=$tid.$type.$n_type{$type};Parent=$tid");
    }
    $new_block{$gid} = { lines => \@lines, start => $m_start, end => $m_end, model_source => $model_source };
}
close $rep;

# write: SUPPORTED genes get the rebuilt model (gene span = model span); others keep theirs
open my $out, ">", $out_gff or die "cant write $out_gff: $!\n";
for my $item (@order) {
    if ($item->[0] eq "line") {
        next if defined $item->[2] && $absorbed_by{ $item->[2] };   # an absorbed gene: now part of a merge
        print $out "$item->[1]\n";
        next;
    }
    my $gid = $item->[1];
    my @f = split /\t/, $gene_info{$gid}{line};
    my $nb = $new_block{$gid};
    if ($nb) {
        @f[3, 4] = ($nb->{start}, $nb->{end});
        if (@{ $gene_info{$gid}{dropped} // [] }) {
            # the merge is of the pieces the model covers
            my $kept = join(",", @{ $gene_info{$gid}{sources} });
            $f[8] =~ s/merged_from=[^;]+/merged_from=$kept/;
        }
        my @absorbed = @{ $gene_info{$gid}{absorbed} // [] };
        if (@absorbed) {
            my $list = join(",", @absorbed);
            $f[8] =~ s/(merged_from=[^;]+)/$1,$list/;
            $f[8] .= ";absorbed=$list";
        }
        $f[8] .= ($gene_attr{$gid} // "") . ";model_source=$nb->{model_source}";
    } else {
        $f[8] .= $gene_attr{$gid} // "";
    }
    print $out join("\t", @f), "\n";
    for my $line ($nb ? @{ $nb->{lines} } : @{ $block{$gid} // [] }) { print $out "$line\n" }
    # the pieces a part-of-a-chain merge left out are genes of their own again
    if ($nb) {
        for my $dropped (@{ $gene_info{$gid}{dropped} // [] }) {
            for my $line (@{ $removed_lines{$dropped} // [] }) { print $out "$line\n" }
        }
    }
}
close $out;
# the absorbed genes join the source genes in the removed-genes GFF
if (%absorbed_by) {
    open my $removed_out, ">>", $removed_gff or die "cant append to $removed_gff: $!\n";
    for my $other (sort keys %absorbed_by) {
        for my $line (@{ $other_lines{$other} // [] }) { print $removed_out "$line\n" }
    }
    close $removed_out;
}
printf STDERR "  part of the chain merged, the other pieces put back: %d merges\n", $n_subchain if $n_subchain;
printf STDERR "  ends completed by a walk in the genome: start codon %d, stop codon %d\n", $n_start_walk, $n_stop_walk;
printf STDERR "  rebuilt from an own transcript: %d\n", $n_from_transcript if %own_orf;
printf STDERR "  neighbouring genes absorbed into a merge: %d\n", $n_absorbed if $n_absorbed;
printf STDERR "miniprot rebuild: %d SUPPORTED (rebuilt; %d by a lower-ranked reference), %d NOT_SUPPORTED (placeholder kept)\n",
    $n_sup, $n_sup_later, $n_not;
printf STDERR "  UTRs put back from the source genes: 5' on %d, 3' on %d of the rebuilt models\n", $n_utr5, $n_utr3;
printf STDERR "  multi-isoform sources: %d rebuilt genes, %d source transcripts not used (isoforms_not_used=)\n",
    $n_iso_genes, $n_iso_dropped if $n_iso_genes;
