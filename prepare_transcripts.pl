#!/usr/bin/perl
use strict;
use warnings;
use Getopt::Long;

## prepare_transcripts.pl
##
## Turns the species' OWN transcripts (a Trinity assembly, IsoSeq transcripts, ...) into the two
## files Mender needs to use them as evidence of their own kind, apart from the proteins of
## other species in subject_fa:
##
##   --out_orfs  FASTA of the complete ORFs (protein). run_mender.pl adds it to the DIAMOND
##               database, so detection (find_split_genes.pl) sees the transcripts' proteins.
##   --out_table one row per ORF: orf_id, transcript, start, end, strand, aa, same_orf_as.
##               start..end are 1-based on the transcript as given, strand + or - (an ORF on the
##               reverse strand of the transcript). find_split_genes.pl ranks these references
##               first; rebuild_with_miniprot.pl aligns the TRANSCRIPT (nucleotides, minimap2)
##               instead of the protein.
##
## Which ORFs:
##   --transdecoder_pep FILE   TransDecoder's .pep for the same transcripts: every ORF of
##                             "type:complete" with len >= --min_aa is taken, with the coordinates
##                             in its header (TRANSCRIPT:start-end(strand)). Preferred: TransDecoder
##                             scores ORFs for coding potential.
##   without it                the longest complete ORF (ATG ... stop) of each transcript, either
##                             strand, >= --min_aa. No coding-potential score: a long ORF on the
##                             wrong strand of a transcript is taken as it comes.
## Complete ORFs only: an ORF with its own start and stop is what gives a rebuilt gene its ends.
## ORFs with the same protein sequence are written once (the first transcript in the file); the
## others are listed in same_orf_as of that row, so isoforms that differ outside the ORF do not
## fill the reference list with copies.
##
## Usage:
##   perl prepare_transcripts.pl --transcripts_fa Trinity.fasta [--transdecoder_pep X.transdecoder.pep]
##        --out_orfs own_orfs.fa --out_table own_orfs.tsv [--min_aa 100]

my ($transcripts_fa, $transdecoder_pep, $out_orfs, $out_table);
my $min_aa = 100;
GetOptions(
    "transcripts_fa=s"   => \$transcripts_fa,
    "transdecoder_pep=s" => \$transdecoder_pep,
    "out_orfs=s"         => \$out_orfs,
    "out_table=s"        => \$out_table,
    "min_aa=i"           => \$min_aa,
) or die "Error in options\n";
for my $required ([transcripts_fa => $transcripts_fa], [out_orfs => $out_orfs], [out_table => $out_table]) {
    die "--$required->[0] is required\n" unless defined $required->[1];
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
sub translate {
    my ($dna) = @_;
    my $protein = "";
    for (my $pos = 0; $pos + 3 <= length $dna; $pos += 3) {
        $protein .= $CODON{ substr($dna, $pos, 3) } // "X";
    }
    return $protein;
}
sub revcomp {
    my ($dna) = @_;
    my $reversed = reverse $dna;
    $reversed =~ tr/ACGTacgt/TGCAtgca/;
    return $reversed;
}

my @orfs;          # { id, transcript, start, end, strand, protein }
my %first_with;    # protein sequence -> index in @orfs of the ORF written
my $n_seen = 0;

sub add_orf {
    my (%orf) = @_;
    $n_seen++;
    if (defined(my $index = $first_with{ $orf{protein} })) {
        push @{ $orfs[$index]{same} }, $orf{id};
        return;
    }
    $first_with{ $orf{protein} } = scalar @orfs;
    push @orfs, { %orf, same => [] };
}

if (defined $transdecoder_pep) {
    # >TRINITY_DN0_c0_g1_i18.p1 TRINITY_DN0_c0_g1~~TRINITY_DN0_c0_g1_i18.p1  ORF type:complete len:470 (+),score=96.85 TRINITY_DN0_c0_g1_i18:168-1412(+)
    open my $pep, "<", $transdecoder_pep or die "cant open $transdecoder_pep: $!\n";
    my ($header, $protein);
    my $take = sub {
        return unless defined $header;
        my ($id) = $header =~ /^>(\S+)/;
        return unless $header =~ /\btype:complete\b/;
        my ($transcript, $start, $end, $strand) = $header =~ /\s(\S+):(\d+)-(\d+)\(([+-])\)\s*$/;
        die "no TRANSCRIPT:start-end(strand) at the end of the TransDecoder header: $header\n" unless defined $strand;
        $protein =~ s/\*$//;
        return if length($protein) < $min_aa || $protein =~ /\*/;
        ($start, $end) = ($end, $start) if $start > $end;
        add_orf(id => $id, transcript => $transcript, start => $start, end => $end, strand => $strand, protein => $protein);
    };
    while (my $line = <$pep>) {
        chomp $line;
        if ($line =~ /^>/) { $take->(); ($header, $protein) = ($line, ""); next }
        $protein .= $line;
    }
    $take->();
    close $pep;
} else {
    # the longest complete ORF of each transcript, either strand
    open my $fa, "<", $transcripts_fa or die "cant open $transcripts_fa: $!\n";
    my ($id, $dna);
    my $take = sub {
        return unless defined $id;
        $dna = uc $dna;
        my %best = (aa => 0);
        for my $strand ("+", "-") {
            my $oriented = $strand eq "+" ? $dna : revcomp($dna);
            for my $frame (0 .. 2) {
                my $protein = translate(substr($oriented, $frame));
                # every M ... * stretch of this frame; the first M after a stop starts the longest ORF there
                while ($protein =~ /(M[^*]*)\*/g) {
                    my $orf = $1;
                    next unless length($orf) > $best{aa};
                    my $aa_start = pos($protein) - length($orf) - 1;         # 0-based residue of the M
                    my $from = $frame + 3 * $aa_start;                       # 0-based on the oriented strand
                    my $to   = $from + 3 * (length($orf) + 1);               # past the stop codon
                    my ($start, $end) = $strand eq "+" ? ($from + 1, $to) : (length($dna) - $to + 1, length($dna) - $from);
                    %best = (aa => length($orf), protein => $orf, start => $start, end => $end, strand => $strand);
                }
            }
        }
        add_orf(id => "$id.orf", transcript => $id, start => $best{start}, end => $best{end}, strand => $best{strand},
                protein => $best{protein}) if $best{aa} >= $min_aa;
    };
    while (my $line = <$fa>) {
        chomp $line;
        if ($line =~ /^>(\S+)/) { $take->(); ($id, $dna) = ($1, ""); next }
        $dna .= $line;
    }
    $take->();
    close $fa;
}

open my $orf_out, ">", $out_orfs or die "cant write $out_orfs: $!\n";
open my $table,   ">", $out_table or die "cant write $out_table: $!\n";
print $table join("\t", qw(orf_id transcript start end strand aa same_orf_as)), "\n";
for my $orf (@orfs) {
    my $aa = length $orf->{protein};
    print $orf_out ">$orf->{id} description:own transcript ORF len:$aa\n$orf->{protein}\n";
    print $table join("\t", $orf->{id}, $orf->{transcript}, $orf->{start}, $orf->{end}, $orf->{strand}, $aa,
                      (@{ $orf->{same} } ? join(",", @{ $orf->{same} }) : ".")), "\n";
}
close $orf_out;
close $table;
printf STDERR "own transcript ORFs: %d complete ORFs >= %d aa, %d different proteins written\n", $n_seen, $min_aa, scalar @orfs;
