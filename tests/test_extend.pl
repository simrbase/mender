#!/usr/bin/perl
use strict;
use warnings;
use File::Temp qw(tempdir);
use FindBin;

# tests/test_extend.pl -- extend_genes.pl on a made-up genome:
#   X1  a 4-exon gene annotated as two lone fragments: G1.1 (exon 4 only, a third of the protein)
#       and P2.1 (exon 1 only). Both hit the full reference protein REFP. G1.1 is extended to the
#       whole gene and absorbs P2.1 (a piece hitting the same reference).
#   X2  the extended gene keeps its ID with the version raised: G1.2 is already taken (an unrelated
#       gene on chrO), so it becomes G1.3; its transcript T1.1 becomes T1.2
#   X3  Alias= carries the old gene ID and the absorbed one (G1.1,P2.1); the transcript's Alias= its
#       old ID (T1.1); merged_from= / absorbed= as before
#   X4  P2.1 is reported ABSORBED_BY:G1.1, the unrelated gene is not a candidate and is kept as is
#   X5  the extended model translates to REFP
#   X6  a neighbour hitting the same reference but longer than the new model is not absorbed:
#       G3.1 (exon 4 of REFQ) is NOT_EXTENDED (OVERLAPS_OTHER_GENE:N4.1:longer_than_model), both kept
# Needs miniprot and samtools in PATH (skipped otherwise). Exit 0 = all pass.

for my $tool (qw(miniprot samtools)) {
  if (system("which $tool > /dev/null 2>&1") != 0) { print "SKIP: $tool not in PATH\n"; exit 0 }
}
my $bin = "$FindBin::Bin/..";
my $dir = tempdir(CLEANUP => 1);
my ($passed, $failed) = (0, 0);
sub check {
  my ($ok, $what, $detail) = @_;
  if ($ok) { $passed++ } else { $failed++; print "FAIL: $what\n" . (defined $detail ? "      got: $detail\n" : '') }
}
sub write_file { my ($path, $text) = @_; open my $fh, '>', $path or die "$path: $!"; print $fh $text; close $fh }

srand(17);
my @AA = split //, 'ACDEFGHIKLMNPQRSTVWY';
my %BACK = (A=>'GCT',C=>'TGT',D=>'GAT',E=>'GAA',F=>'TTT',G=>'GGT',H=>'CAT',I=>'ATT',K=>'AAA',L=>'CTG',
            M=>'ATG',N=>'AAT',P=>'CCT',Q=>'CAA',R=>'CGT',S=>'TCT',T=>'ACT',V=>'GTT',W=>'TGG',Y=>'TAT');
my %CODON = reverse %BACK;
@CODON{qw(TAA TAG TGA)} = ('*') x 3;
sub random_dna { my ($n) = @_; my @nt = qw(A C G T); my $s = ''; for my $i (1 .. $n) { $s .= $nt[int rand 4] } return $s }
sub intron { my ($n) = @_; my $mid = random_dna($n - 4); $mid =~ s/AG$/AC/; return "GT$mid" . "AG" }
sub encode { my ($p) = @_; my $s = ''; for my $aa (split //, $p) { $s .= $BACK{$aa} } return $s }
sub translate { my ($s) = @_; my $p = ''; for (my $i = 0; $i + 3 <= length $s; $i += 3) { $p .= $CODON{substr $s, $i, 3} // 'X' } return $p }

# ---- the gene: 240 aa in four exons (codons 1-50, 51-120, 121-160, 161-240 + stop)
my $protein = 'M';
for my $i (2 .. 240) { $protein .= $AA[int rand @AA] }
my $cds = encode($protein) . 'TAA';
my @cut = (0, 150, 360, 480, length $cds);
my $seq = random_dna(1500);
my @exons;
for my $i (0 .. 3) {
  my $start = length($seq) + 1;
  $seq .= substr($cds, $cut[$i], $cut[$i + 1] - $cut[$i]);
  push @exons, [$start, length $seq];
  $seq .= intron(300) if $i < 3;
}
$seq .= random_dna(1500);
my $other = random_dna(2000);

# ---- X6: a second 4-exon gene (REFQ) on chrL. G3.1 = its exon 4; N4.1 = a longer gene whose single CDS
# is a 400-codon ORF running straight into exon 1 (in frame), so it hits REFQ too but is longer (1,350 nt)
# than the model REFQ gives (723 nt). Absorbing it would replace a longer gene with a shorter one.
my $protein_q = "M";
for my $i (2 .. 240) { $protein_q .= $AA[int rand @AA] }
my $cds_q = encode($protein_q) . "TAA";
my $upstream_orf = "";
for my $i (1 .. 400) { $upstream_orf .= $BACK{ $AA[int rand @AA] } }
my $seq_l = random_dna(1500);
my $n4_start = length($seq_l) + 1;
$seq_l .= $upstream_orf;
my @exons_q;
for my $i (0 .. 3) {
  my $start = length($seq_l) + 1;
  $seq_l .= substr($cds_q, $cut[$i], $cut[$i + 1] - $cut[$i]);
  push @exons_q, [$start, length $seq_l];
  $seq_l .= intron(300) if $i < 3;
}
$seq_l .= random_dna(1500);
write_file("$dir/genome.fa", ">chrE\n$seq\n>chrO\n$other\n>chrL\n$seq_l\n");
system("samtools faidx $dir/genome.fa") == 0 or die "samtools faidx failed\n";
write_file("$dir/ref.fa", ">REFP description:test protein\n$protein\n>REFQ description:test protein 2\n$protein_q\n");

# ---- the annotation: G1.1 = exon 4, P2.1 = exon 1, G1.2 = an unrelated gene on chrO
sub gene_block {
  my ($chr, $gene, $tx, $start, $end) = @_;
  return join("\n", join("\t", $chr, 'test', 'gene', $start, $end, '.', '+', '.', "ID=$gene;Name=$gene"),
                    join("\t", $chr, 'test', 'mRNA', $start, $end, '.', '+', '.', "ID=$tx;Parent=$gene"),
                    join("\t", $chr, 'test', 'exon', $start, $end, '.', '+', '.', "ID=$tx.exon1;Parent=$tx"),
                    join("\t", $chr, 'test', 'CDS',  $start, $end, '.', '+', '0', "ID=$tx.cds1;Parent=$tx")) . "\n";
}
write_file("$dir/annotation.gff", "##gff-version 3\n"
         . gene_block('chrE', 'G1.1', 'T1.1', @{ $exons[3] })
         . gene_block('chrE', 'P2.1', 'T2.1', @{ $exons[0] })
         . gene_block('chrO', 'G1.2', 'T9.1', 101, 400)
         . gene_block("chrL", "G3.1", "T3.1", @{ $exons_q[3] })
         . gene_block("chrL", "N4.1", "T4.1", $n4_start, $exons_q[0][1]));

# ---- step 2's DIAMOND hits (16 columns, run_mender.pl's format): both fragments hit REFP whole
# qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore scovhsp slen qcovhsp qlen
write_file("$dir/diamond.out",
    join("\t", 'T1.1', 'REFP', 100, 80, 0, 0, 1, 80, 161, 240, '1e-50', 160, 33.3, 240, 100, 80) . "\n"
  . join("\t", 'T2.1', 'REFP', 100, 50, 0, 0, 1, 50, 1, 50, '1e-30', 100, 20.8, 240, 100, 50) . "\n"
  . join("\t", "T3.1", "REFQ", 100, 80, 0, 0, 1, 80, 161, 240, "1e-50", 160, 33.3, 240, 100, 80) . "\n"
  . join("\t", "T4.1", "REFQ", 100, 50, 0, 0, 401, 450, 1, 50, "1e-30", 100, 20.8, 240, 11.1, 450) . "\n");
write_file("$dir/removed.gff", "##gff-version 3\n");

my $cmd = "perl $bin/extend_genes.pl --annotation $dir/annotation.gff --diamond $dir/diamond.out"
        . " --ref_fa $dir/ref.fa --genome_fa $dir/genome.fa --removed_gff $dir/removed.gff"
        . " --out $dir/extended.gff --report $dir/extend.tsv --log $dir/extend.log --flank 2000"
        . " --scratch $dir > $dir/run.log 2>&1";
check(system($cmd) == 0, 'extend_genes.pl runs', `tail -5 $dir/run.log`);

# ---- read the result
my (%gene_attr, %mrna_attr, @cds_of_new);
open my $gff, '<', "$dir/extended.gff" or die "extended.gff: $!";
while (my $line = <$gff>) {
  chomp $line;
  my @f = split /\t/, $line;
  next unless @f >= 9;
  my ($id) = $f[8] =~ /ID=([^;]+)/;
  $gene_attr{$id} = $f[8] if $f[2] eq 'gene';
  $mrna_attr{$id} = $f[8] if $f[2] eq 'mRNA';
  push @cds_of_new, [$f[3], $f[4]] if $f[2] eq 'CDS' && $f[8] =~ /Parent=T1\.2(;|$)/;
}
close $gff;
my %report;
open my $rep, '<', "$dir/extend.tsv" or die "extend.tsv: $!";
my $head = <$rep>;
chomp $head;
my @cols = split /\t/, $head;
while (my $row = <$rep>) {
  chomp $row;
  my %r;
  @r{@cols} = split /\t/, $row;
  $report{ $r{gene} } = \%r;
}
close $rep;

my $g13 = $gene_attr{'G1.3'} // '';
check(exists $gene_attr{'G1.3'} && !exists $gene_attr{'G1.1'} && !exists $gene_attr{'P2.1'},
      'X1/X2: G1.1 extended as G1.3 (G1.2 is taken); G1.1 and P2.1 are gone', join(' ', sort keys %gene_attr));
check(($report{'G1.1'}{result} // '') eq 'EXTENDED' && ($report{'G1.1'}{absorbed} // '') eq 'P2.1',
      'X1: extend.tsv: G1.1 EXTENDED, absorbed P2.1', join(' ', $report{'G1.1'}{result} // '-', $report{'G1.1'}{absorbed} // '-'));
check(exists $mrna_attr{'T1.2'}, 'X2: the transcript T1.1 becomes T1.2', join(' ', sort keys %mrna_attr));
check(scalar($g13 =~ /(^|;)Alias=G1\.1,P2\.1(;|$)/), 'X3: gene Alias=G1.1,P2.1', $g13);
check(scalar(($mrna_attr{'T1.2'} // '') =~ /(^|;)Alias=T1\.1(;|$)/), 'X3: transcript Alias=T1.1', $mrna_attr{'T1.2'});
check(scalar($g13 =~ /merged_from=G1\.1,P2\.1(;|$)/) && scalar($g13 =~ /absorbed=P2\.1(;|$)/),
      'X3: merged_from=G1.1,P2.1 and absorbed=P2.1', $g13);
check(($report{'P2.1'}{reason} // '') eq 'ABSORBED_BY:G1.1', 'X4: P2.1 ABSORBED_BY:G1.1', $report{'P2.1'}{reason});
check(!exists $report{'G1.2'} && exists $gene_attr{'G1.2'}, 'X4: the unrelated G1.2 is no candidate and is kept');

# X5: the extended CDS translates to the reference protein
my $new_cds = '';
for my $segment (sort { $a->[0] <=> $b->[0] } @cds_of_new) {
  $new_cds .= substr($seq, $segment->[0] - 1, $segment->[1] - $segment->[0] + 1);
}
my $new_protein = translate($new_cds);
$new_protein =~ s/\*$//;
check($new_protein eq $protein, 'X5: the extended model translates to REFP',
      length($new_protein) . " aa vs " . length($protein));

# X6: a neighbour that hits the same reference but is longer than the new model blocks the extension
check(($report{'G3.1'}{result} // '') eq 'NOT_EXTENDED'
      && ($report{'G3.1'}{reason} // '') eq 'OVERLAPS_OTHER_GENE:N4.1:longer_than_model',
      'X6: G3.1 not extended: OVERLAPS_OTHER_GENE:N4.1:longer_than_model',
      join(' ', $report{'G3.1'}{result} // '-', $report{'G3.1'}{reason} // '-'));
check(exists $gene_attr{'G3.1'} && exists $gene_attr{'N4.1'} && !exists $gene_attr{'G3.2'},
      'X6: G3.1 and the longer N4.1 are both kept unchanged', join(' ', sort keys %gene_attr));

print $failed ? "$failed of " . ($passed + $failed) . " checks FAILED\n" : "all $passed checks passed\n";
exit($failed ? 1 : 0);
