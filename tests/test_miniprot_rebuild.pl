#!/usr/bin/perl
use strict;
use warnings;
use File::Temp qw(tempdir);
use FindBin;

# tests/test_miniprot_rebuild.pl -- merge_split_genes.pl + rebuild_with_miniprot.pl on a made-up genome:
#   M6  a gene split in two by the annotation, fragment A also 20 codons short at the break:
#       SUPPORTED; the rebuilt model has exactly the gene's four exons (real splice sites) and
#       translates to the reference protein
#   M7  two different adjacent genes merged by mistake: NOT_SUPPORTED (the reference covers one)
#   M8  the reference's N-terminus differs from the gene's: miniprot starts downstream of the start
#       codon; the 5' fragment's own ATG completes the model (start_codon=from_fragment)
#   M9  the reference's C-terminus differs: miniprot ends before the stop codon; the 3' fragment's own
#       stop completes the model (stop_codon=from_fragment)
#   M10 rebuild_candidates lists an unrelated protein first, then the gene's: the first is tried and
#       fails, the second SUPPORTS it (miniprot_ref_rank=2, refs_tried=2); miniprot.tsv reports
#       it as rebuild_ref, with its description (rebuild_ref_desc)
# (M6-M9 tables have tiling_ref only, no rebuild_candidates: the rebuild falls back to it)
#   M11 the false merge given two candidates is still NOT_SUPPORTED, and the best-ranked
#       candidate's result is the one reported
#   M12 --max_refs 1: only the first candidate is tried, so M10's merge is NOT_SUPPORTED
#   U1  the split gene with UTRs (A: a 5' UTR exon + an untranslated start of exon 1; B: a 3'
#       UTR exon + an untranslated end of exon 4): the rebuilt start and stop are the pieces'
#       own, so both UTRs are put back (exons, five/three_prime_UTR features, utr5=/utr3=)
#   U2  A annotated from an internal ATG 10 codons in (its "UTR" holds real coding sequence):
#       the rebuilt start is upstream of A's, so A's 5' UTR is NOT put back (utr5=none); B's 3'
#       UTR still is
#   (M6: sources without UTRs -> utr5=none, utr3=none, exons = CDS)
#   I1  A has two isoforms: A-RA (the real one, with UTRs) and A-RB, an unrelated 300-aa ORF
#       upstream -- the LONGER CDS. The rebuild takes the UTR from the isoform that fits (A-RA),
#       writes one transcript, and records placeholder_transcripts=2, source_isoforms=A:2,
#       isoforms_not_used=A-RB
#   S1  step 8 without the rebuild (needs gffread and diamond): A's second isoform is a 60-aa
#       unrelated ORF; its cross-product transcript (60 unrelated aa + B) is dropped from the
#       PASS gene for low coverage (dropped_transcripts_low_cov=), the good one is kept
# Needs miniprot and samtools in PATH (skipped otherwise). Exit 0 = all pass.

for my $tool (qw(miniprot samtools)) {
  if (system("which $tool > /dev/null 2>&1") != 0) { print "SKIP: $tool not in PATH\n"; exit 0 }
}
my $dir = tempdir(CLEANUP => 1);
my ($passed, $failed) = (0, 0);
# a regex match passed straight to check() is wrapped in scalar(): in list context a FAILED match
# returns an empty list, which shifts the arguments and makes the description the (true) result
sub check {
  my ($ok, $what, $detail) = @_;
  if ($ok) { $passed++ } else { $failed++; print "FAIL: $what\n" . (defined $detail ? "      got: $detail\n" : '') }
}
sub write_file { my ($p, $t) = @_; open my $fh, '>', $p or die "$p: $!"; print $fh $t; close $fh }

srand(11);
my @AA = split //, 'ACDEFGHIKLMNPQRSTVWY';
my %BACK = (A=>'GCT',C=>'TGT',D=>'GAT',E=>'GAA',F=>'TTT',G=>'GGT',H=>'CAT',I=>'ATT',K=>'AAA',L=>'CTG',
            M=>'ATG',N=>'AAT',P=>'CCT',Q=>'CAA',R=>'CGT',S=>'TCT',T=>'ACT',V=>'GTT',W=>'TGG',Y=>'TAT');
my %CODON = reverse %BACK;
@CODON{qw(TAA TAG TGA)} = ('*') x 3;
sub random_residues { my ($n) = @_; my $p = ''; for my $i (1 .. $n) { $p .= $AA[int rand @AA] } return $p }
sub random_protein { my ($n) = @_; return 'M' . random_residues($n - 1) }
sub random_dna { my ($n) = @_; my @nt = qw(A C G T); my $s = ''; for my $i (1 .. $n) { $s .= $nt[int rand 4] } return $s }
sub intron { my ($n) = @_; my $mid = random_dna($n - 4); $mid =~ s/AG$/AC/; return "GT$mid" . "AG" }
sub encode { my ($p) = @_; my $s = ''; for my $aa (split //, $p) { $s .= $BACK{$aa} } return $s }
# named comparator: sort passes the two elements in @_ (the ($$) prototype)
sub by_start($$) { my ($left, $right) = @_; return $left->[1] <=> $right->[1] }
sub translate { my ($s) = @_; my $p = ''; for (my $i = 0; $i + 3 <= length $s; $i += 3) { $p .= $CODON{substr $s, $i, 3} // 'X' } return $p }

# ---- a gene of four exons; the annotation split it after exon 2 (fragment A: exons 1-2 + a stop
# read into intron 2; fragment B: from an internal ATG at the start of exon 3)
my $protein = random_protein(240);
substr($protein, 120, 1) = 'M';                       # exon 3 begins at codon 121: an ATG B can start at
substr($protein, 10, 1) = 'M';                        # codon 11: the internal ATG U2's piece A starts at
my $gene_cds = encode($protein) . 'TAA';
my @cut = (0, 150, 360, 480, length $gene_cds);           # exon boundaries in the CDS (codon-aligned at 360)
my @exon_seq;
for my $i (0 .. 3) { push @exon_seq, substr($gene_cds, $cut[$i], $cut[$i + 1] - $cut[$i]) }
my @intron_len = (220, 400, 260);

# chrS: the split gene;  chrW: two unrelated genes side by side (M7)
my ($seq, @exons) = (random_dna(3000));
for my $i (0 .. 3) {
  push @exons, [length($seq) + 1, length($seq) + length $exon_seq[$i]];
  $seq .= $exon_seq[$i];
  $seq .= intron($intron_len[$i]) if $i < 3;
}
$seq .= random_dna(3000);
my %chr = (chrS => $seq);
# the genome sequence of CDS segments [chr, start, end, phase], joined in order
sub cds_sequence { my @segs = @_; my $nt = ''; for my $seg (@segs) { $nt .= substr($chr{ $seg->[0] }, $seg->[1] - 1, $seg->[2] - $seg->[1] + 1) } return $nt }

# M8: the same genome, but the reference protein's first 30 aa differ from the gene's
my $ref_ntdiff = random_protein(30) . substr($protein, 30);
my $ref_ctdiff = substr($protein, 0, -30) . random_residues(30);   # M9

# M7: gene X (one exon) then gene Y (one exon), unrelated proteins
my $px = random_protein(200); my $py = random_protein(180);
my $w = random_dna(3000);
my $x_start = length($w) + 1; $w .= encode($px) . 'TAA'; my $x_end = length $w;
$w .= random_dna(1500);
my $y_start = length($w) + 1; $w .= encode($py) . 'TAG'; my $y_end = length $w;
$w .= random_dna(3000);
$chr{chrW} = $w;

# the 3000-nt upstream flank of chrS gets two unrelated ORFs, used as alternative isoforms of
# A: a 300-aa one at 201-1100 (I1) and a 60-aa one at 1501-1680 (S1). Drawn last, so the
# random genome the other tests were designed on is unchanged.
my $alt_long  = 'M' . random_residues(299);
my $alt_short = 'M' . random_residues(59);
substr($chr{chrS}, 200, 900)  = encode($alt_long);
substr($chr{chrS}, 1500, 180) = encode($alt_short);

my $fa = '';
for my $c (sort keys %chr) { $fa .= ">$c\n" . join("\n", $chr{$c} =~ /(.{1,60})/g) . "\n" }
write_file("$dir/genome.fa", $fa);
system("samtools faidx $dir/genome.fa") == 0 or die "samtools faidx failed\n";

# annotation: A = exons 1-2 with a stop codon read on into intron 2 (the annotation's error);
# B = exons 3-4. Coordinates of the stop: first 3 bases of intron 2 are GT? -> use the TAA we place.
# To give A a real stop, A's last CDS ends at exon 2's end and the next 3 bases (intron start "GT.")
# are not a stop; so A is given the in-frame stop by extending its CDS 3 bases into the intron only
# when those bases are a stop. Simplest honest model: A ends at exon 2 without a stop (partial model).
my @gff = ('##gff-version 3');
my $g = sub { my ($c, $id, $strand, @ex) = @_;
  my ($s, $e) = ($ex[0][0], $ex[-1][1]);
  push @gff, join("\t", $c, 'maker', 'gene', $s, $e, '.', $strand, '.', "ID=$id"),
             join("\t", $c, 'maker', 'mRNA', $s, $e, '.', $strand, '.', "ID=$id-RA;Parent=$id");
  my $coding = 0; my $n = 0;
  for my $x (@ex) { $n++;
    push @gff, join("\t", $c, 'maker', 'exon', @$x, '.', $strand, '.', "ID=$id-RA:e$n;Parent=$id-RA");
    push @gff, join("\t", $c, 'maker', 'CDS', @$x, '.', $strand, (3 - $coding % 3) % 3, "ID=$id-RA:c$n;Parent=$id-RA");
    $coding += $x->[1] - $x->[0] + 1 }
};
# fragment A is also wrong at the break: its exon 2 ends 60 nt early (20 codons lost), as a
# predictor's error there would be; only a rebuild from the protein recovers them
$g->('chrS', 'A', '+', $exons[0], [$exons[1][0], $exons[1][1] - 60]);
$g->('chrS', 'B', '+', @exons[2, 3]);
$g->('chrW', 'X', '+', [$x_start, $x_end]);
$g->('chrW', 'Y', '+', [$y_start, $y_end]);
write_file("$dir/in.gff", join("\n", @gff) . "\n");

# U1 / U2: the same genes with UTRs, given explicit exons and CDS segments (phases from the CDS)
my $g_utr = sub { my ($c, $id, $strand, $exon_list, $cds_list) = @_;
  my @lines = (join("\t", $c, 'maker', 'gene', $exon_list->[0][0], $exon_list->[-1][1], '.', $strand, '.', "ID=$id"),
               join("\t", $c, 'maker', 'mRNA', $exon_list->[0][0], $exon_list->[-1][1], '.', $strand, '.', "ID=$id-RA;Parent=$id"));
  my $n = 0;
  for my $x (@$exon_list) { $n++; push @lines, join("\t", $c, 'maker', 'exon', @$x, '.', $strand, '.', "ID=$id-RA:e$n;Parent=$id-RA") }
  my $coding = 0; $n = 0;
  for my $x (@$cds_list) { $n++;
    push @lines, join("\t", $c, 'maker', 'CDS', @$x, '.', $strand, (3 - $coding % 3) % 3, "ID=$id-RA:c$n;Parent=$id-RA");
    $coding += $x->[1] - $x->[0] + 1 }
  return @lines;
};
my ($e0s, $e0e, $e1s, $e1e, $e2s, $e2e, $e3s, $e3e) = map { @$_ } @exons;
my @b_utr = $g_utr->('chrS', 'B', '+', [[$e2s, $e2e], [$e3s, $e3e + 80], [$e3e + 301, $e3e + 400]], [[$e2s, $e2e], [$e3s, $e3e]]);
my @xy = grep { /^chrW/ } @gff;
write_file("$dir/in_utr.gff", join("\n", '##gff-version 3',
  $g_utr->('chrS', 'A', '+', [[$e0s - 300, $e0s - 201], [$e0s - 50, $e0e], [$e1s, $e1e - 60]], [[$e0s, $e0e], [$e1s, $e1e - 60]]),
  @b_utr, @xy) . "\n");
# I1 / S1: A with a second isoform A-RB on an alternative ORF upstream (exon = CDS)
for my $iso ([iso => 201, 1100], [iso8 => 1501, 1680]) {
  my ($variant, $alt_s, $alt_e) = @$iso;
  my @a_ra = $g_utr->('chrS', 'A', '+', [[$e0s - 300, $e0s - 201], [$e0s - 50, $e0e], [$e1s, $e1e - 60]], [[$e0s, $e0e], [$e1s, $e1e - 60]]);
  $a_ra[0] = join("\t", 'chrS', 'maker', 'gene', $alt_s, $e1e - 60, '.', '+', '.', 'ID=A');
  my @a_rb = (join("\t", 'chrS', 'maker', 'mRNA', $alt_s, $alt_e, '.', '+', '.', 'ID=A-RB;Parent=A'),
              join("\t", 'chrS', 'maker', 'exon', $alt_s, $alt_e, '.', '+', '.', 'ID=A-RB:e1;Parent=A-RB'),
              join("\t", 'chrS', 'maker', 'CDS',  $alt_s, $alt_e, '.', '+', 0,   'ID=A-RB:c1;Parent=A-RB'));
  write_file("$dir/in_$variant.gff", join("\n", '##gff-version 3', @a_ra, @a_rb, @b_utr, @xy) . "\n");
}
write_file("$dir/in_moved.gff", join("\n", '##gff-version 3',
  $g_utr->('chrS', 'A', '+', [[$e0s - 50, $e0e], [$e1s, $e1e - 60]], [[$e0s + 30, $e0e], [$e1s, $e1e - 60]]),
  @b_utr, @xy) . "\n");
write_file("$dir/ref.fa", ">REFP description:the gene's own protein\n$protein\n>REFND\n$ref_ntdiff\n>REFCD\n$ref_ctdiff\n>REFX\n$px\n");
write_file("$dir/merges.txt", join("\t", qw(merge_id genes_in_order flag max_tiling_hits tiling_cov_pct tiling_ref)) . "\n"
  . "merge_1\tA,B\tCLEAN\t3\t95\tREFP\nmerge_2\tX,Y\tCLEAN\t3\t95\tREFX\n");
write_file("$dir/merges_nd.txt", join("\t", qw(merge_id genes_in_order flag max_tiling_hits tiling_cov_pct tiling_ref)) . "\n"
  . "merge_1\tA,B\tCLEAN\t3\t95\tREFND\n");
write_file("$dir/merges_cd.txt", join("\t", qw(merge_id genes_in_order flag max_tiling_hits tiling_cov_pct tiling_ref)) . "\n"
  . "merge_1\tA,B\tCLEAN\t3\t95\tREFCD\n");
write_file("$dir/merges_multi.txt", join("\t", qw(merge_id genes_in_order flag max_tiling_hits tiling_cov_pct tiling_ref rebuild_candidates)) . "\n"
  . "merge_1\tA,B\tCLEAN\t3\t95\tREFX\tREFX,REFP\nmerge_2\tX,Y\tCLEAN\t3\t95\tREFX\tREFX,REFP\n");

my $bin = "$FindBin::Bin/..";
system("perl $bin/merge_split_genes.pl --genome_fa $dir/genome.fa --removed $dir/removed.gff $dir/merges.txt $dir/in.gff $dir/merged.gff > $dir/merge.log 2>&1") == 0
  or die "merge failed: " . `tail -3 $dir/merge.log`;
my $rebuild = sub { my ($table, $tag, $extra, $merged, $removed) = @_;
  $merged //= "$dir/merged.gff"; $removed //= "$dir/removed.gff";
  my $st = system("perl $bin/rebuild_with_miniprot.pl --merged_gff $merged --removed_gff $removed "
                . "--merge_table $table --ref_fa $dir/ref.fa --genome_fa $dir/genome.fa --out $dir/rebuilt_$tag.gff "
                . "--report $dir/mp_$tag.tsv --scratch $dir --flank 2000 " . ($extra // '') . " > $dir/rebuild_$tag.log 2>&1");
  check($st == 0, "rebuild_with_miniprot.pl runs ($tag)", `tail -3 $dir/rebuild_$tag.log`);
  my (%gene, %cds, %tx_merge, %feat);   # %cds: merge_id -> CDS segments; %feat: merge_id -> type -> [[start, end]]
  open my $fh, '<', "$dir/rebuilt_$tag.gff" or return ({}, {}, {});
  while (my $line = <$fh>) { chomp $line; my @f = split /\t/, $line; next unless @f >= 9 && $f[1] eq 'Mender';
    my ($m) = $f[8] =~ /merge_id=([^;]+)/;
    my ($id) = $f[8] =~ /ID=([^;]+)/;
    $gene{$m} = $f[8] if $f[2] eq 'gene';
    $tx_merge{$id} = $m if $f[2] eq 'mRNA';
    if ($f[2] eq 'CDS') { my ($p) = $f[8] =~ /Parent=([^;]+)/; push @{$cds{ $tx_merge{$p} // '' }}, [@f[0, 3, 4, 7]] }
    if ($f[2] =~ /^(?:exon|five_prime_UTR|three_prime_UTR|mRNA)$/) {
      my ($p) = $f[8] =~ /Parent=([^;]+)/;
      my $m_of = $f[2] eq 'mRNA' ? $m : $tx_merge{$p // ''} // '';
      push @{ $feat{$m_of}{ $f[2] } }, "$f[3]-$f[4]" } }
  close $fh;
  return (\%gene, \%cds, \%feat);
};
my ($gene, $cds, $feat) = $rebuild->("$dir/merges.txt", 'main');

# M6: SUPPORTED, exons = the gene's, translation = the protein
my @segs = sort by_start @{ $cds->{merge_1} // [] };
my (@got, @want);
for my $seg (@segs) { push @got, "$seg->[1]-$seg->[2]" }
for my $exon (@exons) { push @want, "$exon->[0]-$exon->[1]" }
my $got_exons = join(' ', @got);
my $want_exons = join(' ', @want);
$want_exons =~ s/-(\d+)$/'-' . $1/e;
check(scalar(($gene->{merge_1} // '') =~ /miniprot_support=SUPPORTED/), 'M6: a split gene is SUPPORTED', $gene->{merge_1});
my $nt = cds_sequence(@segs);
(my $tr = translate($nt)) =~ s/\*$//;
check($tr eq $protein, 'M6: the rebuilt model translates to the reference protein', substr($tr, 0, 60) . '...');
check(@segs == 4 && $segs[0][1] == $exons[0][0] && $segs[1][1] == $exons[1][0] && $segs[1][2] == $exons[1][1]
      && $segs[2][1] == $exons[2][0] && $segs[3][1] == $exons[3][0],
      'M6: the rebuilt model has the gene\'s four exons, with its real splice sites', "$got_exons vs $want_exons");
check(($gene->{merge_1} // '') =~ /start_codon=present/ && ($gene->{merge_1} // '') =~ /stop_codon=present/,
      'M6: start and stop codons present', $gene->{merge_1});
check(($gene->{merge_1} // '') =~ /utr5=none;utr3=none/ && !$feat->{merge_1}{five_prime_UTR} && !$feat->{merge_1}{three_prime_UTR}
      && join(' ', @{ $feat->{merge_1}{exon} // [] }) eq $got_exons,
      'M6: sources without UTRs -> no UTR, exons = CDS', $gene->{merge_1});

# M7: NOT_SUPPORTED
check(scalar(($gene->{merge_2} // '') =~ /miniprot_support=NOT_SUPPORTED:.*covers_1_of_2_sources/),
      'M7: two different genes merged by mistake: NOT_SUPPORTED (covers 1 of 2)', $gene->{merge_2});

# M8: N-terminus differs -> start completed from fragment A
my ($gene_nd, $cds_nd) = $rebuild->("$dir/merges_nd.txt", 'nd');
check(($gene_nd->{merge_1} // '') =~ /miniprot_support=SUPPORTED/ && ($gene_nd->{merge_1} // '') =~ /start_codon=from_fragment:A/,
      'M8: miniprot starts downstream of the ATG; fragment A\'s start completes the model', $gene_nd->{merge_1});
my @s8 = sort by_start @{ $cds_nd->{merge_1} // [] };
my $nt8 = cds_sequence(@s8);
(my $tr8 = translate($nt8)) =~ s/\*$//;
check($tr8 eq $protein, 'M8: the completed model translates to the whole gene, from its M', substr($tr8, 0, 40) . '...');

# M9: C-terminus differs -> stop completed from fragment B
my ($gene_cd, $cds_cd) = $rebuild->("$dir/merges_cd.txt", 'cd');
check(scalar(($gene_cd->{merge_1} // '') =~ /stop_codon=from_fragment:B/), 'M9: miniprot ends before the stop; fragment B\'s stop completes the model', $gene_cd->{merge_1});
my @s9 = sort by_start @{ $cds_cd->{merge_1} // [] };
my $nt9 = cds_sequence(@s9);
my $tr9 = translate($nt9);
check($tr9 eq "$protein*", 'M9: the completed model translates to the whole gene and ends in its stop codon', substr($tr9, -40));

# M10-M12: several candidate references, tried best-ranked first
my ($gene_mu) = $rebuild->("$dir/merges_multi.txt", 'multi');
my $m10 = $gene_mu->{merge_1} // '';
check($m10 =~ /miniprot_support=SUPPORTED;/ && $m10 =~ /miniprot_ref=REFP;/ && $m10 =~ /miniprot_ref_rank=2;/ && $m10 =~ /miniprot_refs_tried=2;/,
      'M10: the first candidate fails, the second (the gene\'s own protein) SUPPORTS the merge', $m10);
my $m11 = $gene_mu->{merge_2} // '';
check($m11 =~ /miniprot_support=NOT_SUPPORTED:/ && $m11 =~ /miniprot_ref=REFX;/ && $m11 =~ /miniprot_refs_tried=2/,
      'M11: a false merge stays NOT_SUPPORTED with two candidates; the best-ranked one is reported', $m11);
my (%mp_col, %mp_row);
open my $mpf, '<', "$dir/mp_multi.tsv" or die "mp_multi.tsv: $!";
my $mp_hdr = <$mpf>;
chomp $mp_hdr;
my @mp_hdr = split /\t/, $mp_hdr;
for my $i (0 .. $#mp_hdr) { $mp_col{ $mp_hdr[$i] } = $i }
while (my $line = <$mpf>) { chomp $line; my @f = split /\t/, $line; $mp_row{ $f[1] } = \@f }
close $mpf;
check(defined $mp_col{rebuild_ref} && defined $mp_col{rebuild_ref_desc} && !defined $mp_col{ref},
      'M10: miniprot.tsv has rebuild_ref and rebuild_ref_desc columns (no bare ref)', $mp_hdr);
check(($mp_row{merge_1}[ $mp_col{rebuild_ref} // 0 ] // '') eq 'REFP'
      && ($mp_row{merge_1}[ $mp_col{rebuild_ref_desc} // 0 ] // '') eq "the gene's own protein",
      'M10: rebuild_ref = the candidate the model was built from, with its description',
      join(' | ', @{ $mp_row{merge_1} // [] }));
my ($gene_one) = $rebuild->("$dir/merges_multi.txt", 'one', '--max_refs 1');
my $m12 = $gene_one->{merge_1} // '';
check($m12 =~ /miniprot_support=NOT_SUPPORTED:/ && $m12 =~ /miniprot_refs_tried=1/,
      'M12: --max_refs 1 tries only the first candidate', $m12);

# U1 / U2: UTRs
for my $variant (qw(utr moved iso iso8)) {
  system("perl $bin/merge_split_genes.pl --genome_fa $dir/genome.fa --removed $dir/removed_$variant.gff $dir/merges.txt "
       . "$dir/in_$variant.gff $dir/merged_$variant.gff > $dir/merge_$variant.log 2>&1") == 0
    or die "merge ($variant) failed: " . `tail -3 $dir/merge_$variant.log`;
}
my ($gene_u, $cds_u, $feat_u) = $rebuild->("$dir/merges.txt", 'u1', '', "$dir/merged_utr.gff", "$dir/removed_utr.gff");
my $u1 = $gene_u->{merge_1} // '';
my $f1 = $feat_u->{merge_1} // {};
check($u1 =~ /miniprot_support=SUPPORTED;/ && $u1 =~ /utr5=from_fragment:A-RA;utr3=from_fragment:B-RA/,
      'U1: both ends are the pieces\' own -> utr5=from_fragment:A-RA, utr3=from_fragment:B-RA', $u1);
check($u1 !~ /source_isoforms|isoforms_not_used/, 'U1: single-transcript sources -> no isoform attributes', $u1);
my $want_u1 = join(' ', ($e0s - 300) . '-' . ($e0s - 201), ($e0s - 50) . "-$e0e", "$e1s-$e1e", "$e2s-$e2e",
                   "$e3s-" . ($e3e + 80), ($e3e + 301) . '-' . ($e3e + 400));
check(join(' ', @{ $f1->{exon} // [] }) eq $want_u1,
      'U1: exons = A\'s UTR exon + exon 1 from A\'s exon start, the rebuilt exons, exon 4 to B\'s exon end + B\'s UTR exon',
      join(' ', @{ $f1->{exon} // [] }) . " vs $want_u1");
check(join(' ', @{ $f1->{five_prime_UTR} // [] }) eq ($e0s - 300) . '-' . ($e0s - 201) . ' ' . ($e0s - 50) . '-' . ($e0s - 1)
      && join(' ', @{ $f1->{three_prime_UTR} // [] }) eq ($e3e + 1) . '-' . ($e3e + 80) . ' ' . ($e3e + 301) . '-' . ($e3e + 400),
      'U1: five_prime_UTR / three_prime_UTR features = exon parts outside the CDS',
      join(' ', @{ $f1->{five_prime_UTR} // [] }) . ' / ' . join(' ', @{ $f1->{three_prime_UTR} // [] }));
my @su = sort by_start @{ $cds_u->{merge_1} // [] };
(my $tru = translate(cds_sequence(@su))) =~ s/\*$//;
check($tru eq $protein && ($f1->{mRNA}[0] // '') eq ($e0s - 300) . '-' . ($e3e + 400),
      'U1: the CDS is unchanged (translates to the protein); the mRNA spans the UTRs', ($f1->{mRNA}[0] // '') . ' ' . substr($tru, 0, 30));
my ($gene_m, $cds_m, $feat_m) = $rebuild->("$dir/merges.txt", 'u2', '', "$dir/merged_moved.gff", "$dir/removed_moved.gff");
my $u2 = $gene_m->{merge_1} // '';
my $f2 = $feat_m->{merge_1} // {};
check($u2 =~ /start_codon=present/ && $u2 =~ /utr5=none;utr3=from_fragment:B-RA/ && !$f2->{five_prime_UTR}
      && ($f2->{exon}[0] // '') eq "$e0s-$e0e",
      'U2: the rebuilt start is upstream of A\'s annotated start -> A\'s 5\' UTR is not put back; B\'s 3\' UTR is',
      "$u2 / first exon " . ($f2->{exon}[0] // ''));

# I1: a multi-isoform piece
my ($gene_i, undef, $feat_i) = $rebuild->("$dir/merges.txt", 'i1', '', "$dir/merged_iso.gff", "$dir/removed_iso.gff");
my $i1 = $gene_i->{merge_1} // '';
check($i1 =~ /miniprot_support=SUPPORTED;/ && $i1 =~ /start_codon=present/ && $i1 =~ /utr5=from_fragment:A-RA;utr3=from_fragment:B-RA/,
      'I1: the UTR comes from the isoform that fits (A-RA), not the longer-CDS A-RB', $i1);
check($i1 =~ /placeholder_transcripts=2;source_isoforms=A:2;isoforms_not_used=A-RB(;|$)/,
      'I1: placeholder_transcripts=2, source_isoforms=A:2, isoforms_not_used=A-RB', $i1);
check(scalar(@{ $feat_i->{merge_1}{mRNA} // [] }) == 1, 'I1: the rebuilt gene has one transcript',
      scalar(@{ $feat_i->{merge_1}{mRNA} // [] }));

# S1: step 8 on the placeholder (no rebuild) of a multi-isoform merge
if (system("which gffread > /dev/null 2>&1") == 0 && system("which diamond > /dev/null 2>&1") == 0) {
  my $st = system("perl $bin/validate_merge_translation.pl --merged_gff $dir/merged_iso8.gff --genome_fa $dir/genome.fa "
                . "--ref_fa $dir/ref.fa --out $dir/val8 > $dir/val8.log 2>&1");
  check($st == 0, 'S1: validate_merge_translation.pl runs', `tail -3 $dir/val8.log`);
  my ($gene_line, @mrna);
  open my $pf, '<', "$dir/val8/pass.gff3" or die "pass.gff3: $!";
  while (my $line = <$pf>) { my @f = split /\t/, $line; next unless @f >= 9;
    $gene_line = $f[8] if $f[2] eq 'gene' && $f[8] =~ /merge_id=merge_1;/;
    push @mrna, $f[8] if $f[2] eq 'mRNA' && $f[8] =~ /merge_id=merge_1(;|$)/ }
  close $pf;
  check(defined $gene_line && scalar(@mrna) == 1 && $mrna[0] =~ /merged_from=A-RA,B-RA/,
        'S1: the gene PASSes and keeps only the good transcript (A-RA+B-RA)', join(' | ', $gene_line // 'no PASS gene', @mrna));
  check(defined $gene_line && $gene_line =~ /dropped_transcripts_low_cov=\S*/ && $gene_line !~ /dropped_transcripts_internal_stop/,
        'S1: the unrelated-ORF transcript is dropped for low coverage (dropped_transcripts_low_cov=)', $gene_line);

  # V1/V2: the same PASS gene, tagged as supported by one reference species
  open my $in8, '<', "$dir/merged_iso8.gff" or die "merged_iso8.gff: $!";
  open my $out8, '>', "$dir/merged_iso8_onesp.gff" or die "merged_iso8_onesp.gff: $!";
  while (my $line = <$in8>) {
    my @f = split /\t/, $line;
    if (@f >= 9 && $f[2] eq 'gene' && $f[8] =~ /merge_id=merge_1;/) { $line =~ s/\n$/;support_species=REFP\n/ }
    print {$out8} $line;
  }
  close $in8; close $out8;
  my $result_of = sub {   # overall_result and fail_reasons of merge_1 in a step-8 report
    my ($report) = @_;
    open my $rf, '<', $report or return ('', '');
    my $head = <$rf>; chomp $head; my @cols = split /\t/, $head; my %at;
    for my $i (0 .. $#cols) { $at{ $cols[$i] } = $i }
    while (my $row = <$rf>) { chomp $row; my @f = split /\t/, $row;
      return ($f[ $at{overall_result} ], $f[ $at{fail_reasons} ]) if $f[ $at{merge_id} ] eq 'merge_1' }
    return ('', '');
  };
  system("perl $bin/validate_merge_translation.pl --merged_gff $dir/merged_iso8_onesp.gff --genome_fa $dir/genome.fa "
       . "--ref_fa $dir/ref.fa --out $dir/val8v1 > $dir/val8v1.log 2>&1");
  my ($v1, $v1why) = $result_of->("$dir/val8v1/report.tsv");
  check($v1 eq 'REVIEW' && $v1why eq 'FEW_SPECIES:REFP',
        'V1: one supporting species -> REVIEW, fail_reasons FEW_SPECIES:REFP (default review_species 2)', "$v1 $v1why");
  system("perl $bin/validate_merge_translation.pl --merged_gff $dir/merged_iso8_onesp.gff --genome_fa $dir/genome.fa "
       . "--ref_fa $dir/ref.fa --out $dir/val8v2 --review_species 1 > $dir/val8v2.log 2>&1");
  my ($v2) = $result_of->("$dir/val8v2/report.tsv");
  check($v2 eq 'PASS', 'V2: --review_species 1 turns the check off -> PASS', $v2);
} else {
  print "SKIP S1: gffread / diamond not in PATH\n";
}

# ---- R1-R9: the rules of the rebuild, each on its own annotation of the same gene
{
  my $columns = join("\t", qw(merge_id genes_in_order flag max_tiling_hits tiling_cov_pct tiling_ref)) . "\n";
  # the gene's protein without its first 5 residues (R6) and without its last 5 (R7)
  my $ref_no_start = substr($protein, 5);
  my $ref_no_end   = substr($protein, 0, -5);
  write_file("$dir/ref_rules.fa", ">REFP description:the gene's own protein\n$protein\n>REFND\n$ref_ntdiff\n>REFX\n$px\n"
                                 . ">REFNS\n$ref_no_start\n>REFNE\n$ref_no_end\n");
  # one case: an annotation, a merge row, extra rebuild options -> the merged gene's attributes,
  # its CDS segments, the report row, the whole output GFF
  my $run_case = sub { my ($tag, $annotation, $genes, $reference, $extra) = @_;
    write_file("$dir/in_$tag.gff", join("\n", '##gff-version 3', @$annotation) . "\n");
    if ($reference =~ /,/) {
      my ($first_ref) = split /,/, $reference;
      write_file("$dir/merges_$tag.txt", join("\t", qw(merge_id genes_in_order flag max_tiling_hits tiling_cov_pct tiling_ref rebuild_candidates)) . "\n"
                                       . "merge_1\t$genes\tCLEAN\t3\t95\t$first_ref\t$reference\n");
    } else {
      write_file("$dir/merges_$tag.txt", $columns . "merge_1\t$genes\tCLEAN\t3\t95\t$reference\n");
    }
    system("perl $bin/merge_split_genes.pl --genome_fa $dir/genome.fa --removed $dir/removed_$tag.gff $dir/merges_$tag.txt "
         . "$dir/in_$tag.gff $dir/merged_$tag.gff > $dir/merge_$tag.log 2>&1") == 0 or die "merge ($tag) failed: " . `tail -3 $dir/merge_$tag.log`;
    my $st = system("perl $bin/rebuild_with_miniprot.pl --merged_gff $dir/merged_$tag.gff --removed_gff $dir/removed_$tag.gff "
         . "--merge_table $dir/merges_$tag.txt --ref_fa $dir/ref_rules.fa --genome_fa $dir/genome.fa --out $dir/rebuilt_$tag.gff "
         . "--report $dir/mp_$tag.tsv --scratch $dir --flank 2000 " . ($extra // '') . " > $dir/rebuild_$tag.log 2>&1");
    check($st == 0, "rebuild_with_miniprot.pl runs ($tag)", `tail -3 $dir/rebuild_$tag.log`);
    my ($gene_line, @segments) = ('');
    my $output = '';
    if (open my $fh, '<', "$dir/rebuilt_$tag.gff") {
      while (my $line = <$fh>) { $output .= $line; chomp $line; my @f = split /\t/, $line;
        next unless @f >= 9 && $f[1] eq 'Mender';
        $gene_line = $f[8] if $f[2] eq 'gene';
        push @segments, [@f[0, 3, 4, 7]] if $f[2] eq 'CDS' }
      close $fh;
    }
    my $report = `tail -1 $dir/mp_$tag.tsv`;
    return ($gene_line, [ sort by_start @segments ], $report, $output);
  };
  my @a_lines = $g_utr->('chrS', 'A', '+', [[$e0s, $e0e], [$e1s, $e1e - 60]], [[$e0s, $e0e], [$e1s, $e1e - 60]]);
  my @b_lines = $g_utr->('chrS', 'B', '+', [[$e2s, $e2e], [$e3s, $e3e]], [[$e2s, $e2e], [$e3s, $e3e]]);

  # R1: the identity floor
  my ($floor_gene) = $run_case->('floor', [@a_lines, @b_lines], 'A,B', 'REFND', '--min_identity 0.99');   # miniprot aligns REFND from residue 31 on, at 0.97
  check(scalar($floor_gene =~ /miniprot_support=NOT_SUPPORTED:[^;]*identity_0\.\d\d/), 'R1: a reference under --min_identity does not support the merge (identity_0.xx)', $floor_gene);

  # R2: a piece that would keep a third of its CDS (600 nt of other CDS upstream, 300 nt in the gene)
  my @a_long = $g_utr->('chrS', 'A', '+', [[201, 800], [$e0s, $e0e], [$e1s, $e1e - 60]], [[201, 800], [$e0s, $e0e], [$e1s, $e1e - 60]]);
  my ($cut_gene) = $run_case->('cut', [@a_long, @b_lines], 'A,B', 'REFP');
  check(scalar($cut_gene =~ /miniprot_support=NOT_SUPPORTED:[^;]*keeps_0\.33_of_A/), 'R2: a piece keeping under half its CDS in the model fails the merge (keeps_0.33_of_A)', $cut_gene);

  # R2b / R2c: the same piece, measured on the part of it that aligns to the reference (--diamond
  # gives qstart/qend in columns 7-8). A's protein: 200 residues of upstream sequence no reference
  # has, then the gene's part. Aligned from residue 201: the model keeps all of that -> SUPPORTED.
  # Aligned over all of itself (a complete gene): the model keeps a third -> still keeps_0.33_of_A.
  my $a_aa = int(((800 - 201 + 1) + ($e0e - $e0s + 1) + ($e1e - 60 - $e1s + 1)) / 3);
  write_file("$dir/hits_junk.tsv",     join("\t", 'A-RA', 'REFP', 99, 1, 0, 0, 201, $a_aa) . "\n" . join("\t", 'B-RA', 'REFP', 99, 1, 0, 0, 1, 100) . "\n");
  write_file("$dir/hits_complete.tsv", join("\t", 'A-RA', 'REFP', 99, 1, 0, 0, 1,   $a_aa) . "\n" . join("\t", 'B-RA', 'REFP', 99, 1, 0, 0, 1, 100) . "\n");
  my ($junk_gene) = $run_case->('cut_junk', [@a_long, @b_lines], 'A,B', 'REFP', "--diamond $dir/hits_junk.tsv");
  check(scalar($junk_gene =~ /miniprot_support=SUPPORTED;/), 'R2b: sequence of a piece that aligns to no reference may be left out (kept part measured on the aligned part)', $junk_gene);
  my ($whole_gene) = $run_case->('cut_whole', [@a_long, @b_lines], 'A,B', 'REFP', "--diamond $dir/hits_complete.tsv");
  check(scalar($whole_gene =~ /miniprot_support=NOT_SUPPORTED:[^;]*keeps_0\.33_of_A/), 'R2c: a piece that aligns over all of itself is still not cut down (keeps_0.33_of_A)', $whole_gene);

  # E1: a reference whose description matches --exclude_ref_desc is not tried
  my ($excl_gene, undef, $excl_row) = $run_case->('excl', [@a_lines, @b_lines], 'A,B', 'REFP', "--exclude_ref_desc 'own protein'");
  check(scalar($excl_gene =~ /miniprot_support=NOT_SUPPORTED:all_candidates_excluded/) && scalar($excl_row =~ /REFP=excluded_description/),
        'E1: a readthrough-like reference (description match) is never tried; refs_failed says excluded_description', "$excl_gene | $excl_row");

  # S1 / S2: --min_species. REFP and REFND are two "species" (id letters); both align the gene.
  my ($one_gene) = $run_case->('one_species', [@a_lines, @b_lines], 'A,B', 'REFP', '--min_species 2');
  check(scalar($one_gene =~ /miniprot_support=NOT_SUPPORTED:one_species:REFP/), 'S1: one reference species under --min_species 2 -> NOT_SUPPORTED (one_species:REFP)', $one_gene);
  my ($two_gene) = $run_case->('two_species', [@a_lines, @b_lines], 'A,B', 'REFP,REFND', '--min_species 2');
  check($two_gene =~ /miniprot_support=SUPPORTED;/ && $two_gene =~ /miniprot_ref=REFP;/ && $two_gene =~ /support_species=REFP,REFND/,
        'S2: a second species supports it -> SUPPORTED, model from the first, support_species=REFP,REFND', $two_gene);

  # R3-R5: a gene between the pieces that the model runs into. A = exon 1, N = exon 2, B = exons 3-4
  my @a_first = $g_utr->('chrS', 'A', '+', [[$e0s, $e0e]], [[$e0s, $e0e]]);
  my @n_lines = $g_utr->('chrS', 'N', '+', [[$e1s, $e1e]], [[$e1s, $e1e]]);
  write_file("$dir/hits_same.tsv",  "A-RA\tREFP\nN-RA\tREFP\nB-RA\tREFP\n");
  write_file("$dir/hits_other.tsv", "A-RA\tREFP\nN-RA\tREFX\nB-RA\tREFP\n");
  write_file("$dir/hits_none.tsv",  "A-RA\tREFP\nB-RA\tREFP\n");
  my ($same_gene, $same_segments, $same_report, $same_output) = $run_case->('nsame', [@a_first, @n_lines, @b_lines], 'A,B', 'REFP', "--diamond $dir/hits_same.tsv");
  my $removed_same = `cat $dir/removed_nsame.gff`;
  check($same_gene =~ /miniprot_support=SUPPORTED;/ && $same_gene =~ /merged_from=A,B,N;/ && $same_gene =~ /absorbed=N(;|$)/
        && $same_output !~ /\tgene\t[^\n]*ID=N(;|\n)/ && $removed_same =~ /ID=N(;|\n)/ && translate(cds_sequence(@$same_segments)) eq "$protein*",
        'R3: a neighbour hitting the model\'s reference is absorbed (merged_from, absorbed=, out of the GFF, in removed)', $same_gene);
  my ($other_gene) = $run_case->('nother', [@a_first, @n_lines, @b_lines], 'A,B', 'REFP', "--diamond $dir/hits_other.tsv");
  check(scalar($other_gene =~ /miniprot_support=NOT_SUPPORTED:[^;]*overlaps_other_gene:N/), 'R4: a neighbour hitting another reference blocks the merge (overlaps_other_gene:N)', $other_gene);
  my ($none_gene) = $run_case->('nnone', [@a_first, @n_lines, @b_lines], 'A,B', 'REFP', "--diamond $dir/hits_none.tsv");
  check($none_gene =~ /miniprot_support=SUPPORTED;/ && $none_gene =~ /absorbed=N(;|$)/, 'R5: a neighbour with no hit, read in frame, is absorbed', $none_gene);
  my ($blind_gene) = $run_case->('nblind', [@a_first, @n_lines, @b_lines], 'A,B', 'REFP');
  check(scalar($blind_gene =~ /miniprot_support=NOT_SUPPORTED:[^;]*overlaps_other_gene:N/), 'R5: without --diamond an overlapped neighbour blocks the merge', $blind_gene);

  # R6: no start from the reference (its first 5 residues are missing) or from piece A (its CDS starts at
  # codon 11): the walk upstream finds the nearest ATG before any stop
  my @a_late = $g_utr->('chrS', 'A', '+', [[$e0s + 30, $e0e], [$e1s, $e1e - 60]], [[$e0s + 30, $e0e], [$e1s, $e1e - 60]]);
  my ($walk_gene, $walk_segments) = $run_case->('wstart', [@a_late, @b_lines], 'A,B', 'REFNS');
  my ($walked_start) = $walk_gene =~ /start_codon=extended_upstream:(\d+)nt/;
  my $walk_protein = translate(cds_sequence(@$walk_segments));
  check(defined $walked_start && $walked_start % 3 == 0 && $walk_protein =~ /^M/ && "$protein*" =~ /\Q$walk_protein\E$/
        && $walk_gene =~ /completeness=complete/,
        'R6: a model without a start codon is extended upstream to the nearest in-frame ATG (start_codon=extended_upstream, complete)', $walk_gene);
  my ($nowalk_gene) = $run_case->('wstart0', [@a_late, @b_lines], 'A,B', 'REFNS', '--max_start_walk 0');
  check($nowalk_gene =~ /start_codon=incomplete/ && $nowalk_gene =~ /completeness=5prime_partial/,
        'R6: with the walk off the model stays start_codon=incomplete, completeness=5prime_partial', $nowalk_gene);

  # R7: no stop from the reference (its last 5 residues are missing) or from piece B (its CDS ends 33 nt
  # early): the walk downstream reaches the gene's stop codon
  my @b_short = $g_utr->('chrS', 'B', '+', [[$e2s, $e2e], [$e3s, $e3e - 33]], [[$e2s, $e2e], [$e3s, $e3e - 33]]);
  my ($stop_gene, $stop_segments) = $run_case->('wstop', [@a_lines, @b_short], 'A,B', 'REFNE');
  check($stop_gene =~ /stop_codon=extended_downstream:18nt/ && translate(cds_sequence(@$stop_segments)) eq "$protein*" && $stop_gene =~ /completeness=complete/,
        'R7: a model without a stop codon is extended downstream to the first in-frame stop (18 nt: 5 codons and the stop)', $stop_gene);

  # R8: three pieces, the third (C, 300 nt of other sequence 1 kb downstream) not part of the gene: the
  # model covers A and B, so they are merged and C is a gene of its own again
  my @c_lines = $g_utr->('chrS', 'C', '+', [[$e3e + 1001, $e3e + 1300]], [[$e3e + 1001, $e3e + 1300]]);
  my ($chain_gene, $chain_segments, $chain_report, $chain_output) = $run_case->('chain', [@a_lines, @b_lines, @c_lines], 'A,B,C', 'REFP');
  check($chain_gene =~ /miniprot_support=SUPPORTED;/ && $chain_gene =~ /merged_from=A,B;/ && $chain_gene =~ /dropped_pieces=C(;|$)/
        && $chain_output =~ /\tgene\t[^\n]*ID=C(;|\n)/ && translate(cds_sequence(@$chain_segments)) eq "$protein*" && $chain_report =~ /\tC$/,
        'R8: a model covering two of three pieces merges those two; the third goes back as its own gene (dropped_pieces=C)', $chain_gene);
}

# ---- T1-T3: the species' own transcript as the reference (nucleotides, minimap2)
if (system("which minimap2 > /dev/null 2>&1") == 0) {
  # the gene's mRNA: 40 nt of 5' UTR, the four exons, 50 nt of 3' UTR (UTRs = the genome next to the gene)
  my $utr5 = substr($chr{chrS}, $e0s - 41, 40);
  my $utr3 = substr($chr{chrS}, $e3e, 50);
  my $mrna = $utr5 . join('', @exon_seq) . $utr3;
  my ($orf_start, $orf_end) = (41, 40 + length $gene_cds);
  (my $mrna_rc = reverse $mrna) =~ tr/ACGT/TGCA/;
  # the same mRNA with every 12th base of the ORF changed (about 92% identical): another locus's transcript
  my $mrna_far = $mrna;
  for (my $pos = 40 + 6; $pos < 40 + length($gene_cds) - 6; $pos += 12) {
    my $base = substr($mrna_far, $pos, 1);
    substr($mrna_far, $pos, 1) = $base eq 'A' ? 'C' : 'A';
  }
  # TX4: one codon of the ORF missing from the transcript (the genome has it); TX5: the whole
  # mRNA, but its ORF given one base off (the genome does not read from ATG to stop there)
  my $mrna_codon = $mrna; substr($mrna_codon, 40 + 180, 3) = '';
  write_file("$dir/tx.fa", ">TX1\n$mrna\n>TX2\n$mrna_rc\n>TX3\n$mrna_far\n>TX4\n$mrna_codon\n>TX5\n$mrna\n");
  my $table_header = join("\t", qw(orf_id transcript start end strand aa same_orf_as)) . "\n";
  my ($rc_start, $rc_end) = (length($mrna) - $orf_end + 1, length($mrna) - $orf_start + 1);
  write_file("$dir/tx_orfs.tsv", $table_header
    . join("\t", 'TX1.orf', 'TX1', $orf_start, $orf_end, '+', 240, '.') . "\n"
    . join("\t", 'TX2.orf', 'TX2', $rc_start, $rc_end, '-', 240, '.') . "\n"
    . join("\t", 'TX3.orf', 'TX3', $orf_start, $orf_end, '+', 240, '.') . "\n"
    . join("\t", 'TX4.orf', 'TX4', $orf_start, $orf_end - 3, '+', 239, '.') . "\n"
    . join("\t", 'TX5.orf', 'TX5', $orf_start + 1, $orf_end + 1, '+', 240, '.') . "\n");
  write_file("$dir/ref_tx.fa", ">REFP description:the gene's own protein\n$protein\n>TX1.orf\n$protein\n>TX2.orf\n$protein\n>TX3.orf\n$protein\n>TX4.orf\n$protein\n>TX5.orf\n$protein\n");
  my $cols = join("\t", qw(merge_id genes_in_order flag max_tiling_hits tiling_cov_pct tiling_ref rebuild_candidates)) . "\n";
  my $run_tx = sub { my ($tag, $candidates) = @_;
    write_file("$dir/merges_$tag.txt", $cols . "merge_1\tA,B\tCLEAN\t3\t95\tREFP\t$candidates\n");
    system("perl $bin/merge_split_genes.pl --genome_fa $dir/genome.fa --removed $dir/removed_$tag.gff $dir/merges_$tag.txt "
         . "$dir/in.gff $dir/merged_$tag.gff > $dir/merge_$tag.log 2>&1") == 0 or die "merge ($tag) failed\n";
    my $st = system("perl $bin/rebuild_with_miniprot.pl --merged_gff $dir/merged_$tag.gff --removed_gff $dir/removed_$tag.gff "
         . "--merge_table $dir/merges_$tag.txt --ref_fa $dir/ref_tx.fa --genome_fa $dir/genome.fa --out $dir/rebuilt_$tag.gff "
         . "--report $dir/mp_$tag.tsv --scratch $dir --flank 2000 --transcripts_fa $dir/tx.fa --transcript_orfs $dir/tx_orfs.tsv "
         . "> $dir/rebuild_$tag.log 2>&1");
    check($st == 0, "rebuild_with_miniprot.pl runs ($tag)", `tail -3 $dir/rebuild_$tag.log`);
    my ($gene_line, @cds_segments, @exon_list, @utr_types);
    open my $fh, '<', "$dir/rebuilt_$tag.gff" or return ('', [], [], []);
    while (my $line = <$fh>) { chomp $line; my @f = split /\t/, $line; next unless @f >= 9 && $f[1] eq 'Mender';
      $gene_line = $f[8] if $f[2] eq 'gene';
      push @cds_segments, [@f[0, 3, 4, 7]] if $f[2] eq 'CDS';
      push @exon_list, "$f[3]-$f[4]" if $f[2] eq 'exon';
      push @utr_types, $f[2] if $f[2] =~ /UTR/ }
    close $fh;
    my $report = `tail -1 $dir/mp_$tag.tsv`;
    return ($gene_line // '', [ sort by_start @cds_segments ], \@exon_list, \@utr_types, $report);
  };
  my $want_cds = join(' ', "$e0s-$e0e", "$e1s-$e1e", "$e2s-$e2e", "$e3s-$e3e");
  my $want_exon_list = join(' ', ($e0s - 40) . "-$e0e", "$e1s-$e1e", "$e2s-$e2e", "$e3s-" . ($e3e + 50));
  for my $case (['tx1', 'TX1.orf,REFP', 'TX1', 'T1: a transcript given 5\' to 3\''], ['tx2', 'TX2.orf,REFP', 'TX2', 'T2: the same transcript given reverse-complemented']) {
    my ($tag, $candidates, $transcript, $label) = @$case;
    my ($gene_line, $segments, $exon_list, $utr_types, $report) = $run_tx->($tag, $candidates);
    my @got_cds;
    for my $segment (@$segments) { push @got_cds, "$segment->[1]-$segment->[2]" }
    check($gene_line =~ /miniprot_support=SUPPORTED;/ && $gene_line =~ /rebuild_evidence=own_transcript/ && $gene_line =~ /model_source=transcript/
          && $gene_line =~ /miniprot_ref_rank=1;/,
          "$label supports the merge: evidence own_transcript, model from the transcript", $gene_line);
    check(join(' ', @got_cds) eq $want_cds && translate(cds_sequence(@$segments)) eq "$protein*",
          "$label: the CDS is the gene's four exons and reads from M to the stop", join(' ', @got_cds) . " vs $want_cds");
    check(join(' ', @$exon_list) eq $want_exon_list && $gene_line =~ /utr5=from_transcript:$transcript;utr3=from_transcript:$transcript/
          && $gene_line =~ /start_codon=present;stop_codon=present/ && join(' ', sort @$utr_types) eq 'five_prime_UTR three_prime_UTR',
          "$label: exons and UTRs are the transcript's (40 nt 5', 50 nt 3')", join(' ', @$exon_list) . " | $gene_line");
  }
  my ($gene_far, $segments_far, $exons_far, $utrs_far, $report_far) = $run_tx->('tx3', 'TX3.orf,REFP');
  check($gene_far =~ /miniprot_support=SUPPORTED;/ && $gene_far =~ /miniprot_ref=REFP;/ && $gene_far =~ /miniprot_ref_rank=2;/
        && $gene_far =~ /rebuild_evidence=protein/ && $gene_far =~ /model_source=miniprot/,
        'T3: a transcript under 95% identity is not used; the protein reference rebuilds the gene (evidence protein)', $gene_far);
  check($report_far =~ /\tTX3\.orf=[^\t]*identity_0\.\d+/ && $report_far =~ /\tprotein$/,
        'T3: refs_failed records the transcript and its identity; evidence column = protein', $report_far);
  my ($gene_codon, $segments_codon) = $run_tx->('tx4', 'TX4.orf,REFP');
  check($gene_codon =~ /miniprot_support=SUPPORTED;/ && $gene_codon =~ /rebuild_evidence=own_transcript/
        && $gene_codon =~ /transcript_orf_indel=yes/ && translate(cds_sequence(@$segments_codon)) eq "$protein*",
        'T4: a transcript missing one codon of the ORF is used; the CDS is the genome\'s and reads from M to the stop', $gene_codon);
  my ($gene_base, $segments_base, $exons_base, $utrs_base, $report_base) = $run_tx->('tx5', 'TX5.orf,REFP');
  check($gene_base =~ /miniprot_ref=REFP;/ && $gene_base =~ /rebuild_evidence=protein/ && $report_base =~ /TX5\.orf=[^\t]*orf_broken_in_genome/,
        'T5: an ORF that does not read from ATG to stop in the genome is not used (orf_broken_in_genome); the protein rebuilds the gene', $report_base);
} else {
  print "SKIP T1-T5: minimap2 not in PATH\n";
}

# ---- F1: a miniprot run that fails stops the rebuild; it is not reported as no_alignment
{
  my $st = system("perl $bin/rebuild_with_miniprot.pl --merged_gff $dir/merged.gff --removed_gff $dir/removed.gff "
                . "--merge_table $dir/merges.txt --ref_fa $dir/ref.fa --genome_fa $dir/genome.fa --out $dir/rebuilt_fail.gff "
                . "--report $dir/mp_fail.tsv --scratch $dir --flank 2000 --miniprot_bin false > $dir/rebuild_fail.log 2>&1");
  my $log = `cat $dir/rebuild_fail.log`;
  check($st != 0 && $log =~ /miniprot failed on \S+ vs \S+ \(exit 1/,
        'F1: a failing miniprot stops the script with the reference and region named', $log);
}

# G1: every attribute of every Mender line in every rebuild output is key=value (a ';' inside a
# value would leave a bare field that gt rejects)
{
  my @bad;
  opendir my $dh, $dir or die "$dir: $!";
  my @outputs;
  for my $entry (readdir $dh) { push @outputs, $entry if $entry =~ /^rebuilt_.*\.gff$/ }
  for my $file (sort @outputs) {
    open my $fh, '<', "$dir/$file" or next;
    while (my $line = <$fh>) {
      chomp $line;
      my @f = split /\t/, $line;
      next unless @f >= 9 && $f[1] eq 'Mender';
      for my $field (split /;/, $f[8]) { push @bad, "$file: $field" if $field !~ /=/ }
    }
    close $fh;
  }
  closedir $dh;
  check(!@bad, 'G1: no Mender attribute without "=" in any rebuild output', join(' | ', @bad[0 .. ($#bad < 4 ? $#bad : 4)]));
}

print $failed ? "\n$failed FAILED, $passed passed\n" : "all $passed checks passed\n";
exit($failed ? 1 : 0);
