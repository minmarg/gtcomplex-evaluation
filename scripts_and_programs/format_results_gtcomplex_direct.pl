#!/usr/bin/env perl
BEGIN {$^W=1}

use strict;
use File::Basename;
use Getopt::Long;

my  $MYPROGNAME = basename($0);
my  $usage = <<EOIN;

Summarize GTcomplex results.
(C) 2025 Mindaugas Margelevicius, Vilnius University

Usage:
$MYPROGNAME <options>

Options:

-i <filename>   Input directory of GTcomplex results.

-o <filename>   Formatted output file.

-tm1 <TM-score> Query length-normalized TM-score threshold.

-tm2 <TM-score> Reference length-normalized TM-score threshold.

-n <count>      Number of top-scored alignments to output.

-protein        Process protein alignments.

-h              This text.

EOIN

my $INPUT;
my $OUTPUT;
my $COUNT;
my $PROT;
my ($TM1,$TM2) = (0,0);
my $fail = 0;

my $result = GetOptions(
               'i=s'      => \$INPUT,
               'o=s'      => \$OUTPUT,
               'tm1=f'    => \$TM1,
               'tm2=f'    => \$TM2,
               'n=i'      => \$COUNT,
               'protein'  => sub { $PROT = 1; },
               'help|h'   => sub { print $usage; exit(0); }
);

do { print $usage; exit(1); }  unless $result;
do { print STDERR "ERROR: Input file missing or not found.\n"; exit(1); } unless($INPUT && -d $INPUT);
do { print STDERR "ERROR: Output file not specified.\n"; exit(1); } unless($OUTPUT);

opendir(D, $INPUT) or die("ERROR: Failed to open input directory: $INPUT");
my @files = grep { /\.out$/ && -f "$INPUT/$_" } readdir(D);
closedir(D);

my ($qf, $qpname, $rpname,  $qch, $rch,  $qst, $qen, $rst, $ren,  $nrc);
my ($qrec, $rrec,  $qaln, $raln, $nr, $trunc) = ('','','','','',0);
my ($tm1, $tm2, $rmsd, $naln) = (-1,-1,-1,-1);
my ($qc, $rc, $qctt, $rctt,  $qlen, $rlen, $qlentt, $rlentt,  $qnnb, $rnnb, $qnne, $rnne);
my (%R);

foreach my $input(@files)
{
    die("ERROR: Failed to open file: $INPUT/$input") unless open(IF, "$INPUT/$input");
    while(<IF>) {
        last if $fail;
        chomp;
        do {$qf = 1; next} if(/^\s+Query\s+\(/);
        if(/^(\d+)\.\s*$/ || eof(IF) || $qf) {
            if($qaln && $raln && $qst && $rst && $qlen && $rlen) {
                $qnnb = $qst - 1; $qnne = $qlen - $qen;
                $rnnb = $rst - 1; $rnne = $rlen - $ren;
                $qaln = "X"x$qnnb . $qaln . "X"x$qnne;
                $raln = "-"x$qnnb . $raln . "-"x$qnne;
                $qaln = "-"x$rnnb . $qaln . "-"x$rnne;
                $raln = "X"x$rnnb . $raln . "X"x$rnne;
                $qrec .= ">Chn: $qc $qst-$qen\n$qaln\n";
                $rrec .= ">Chn: $rc $rst-$ren\n$raln\n";
            }
            if($qrec && $rrec && !$trunc) {
                my $qid = basename($qpname,('.cif.gz','.cif','.gz'));
                my $rid = basename($rpname,('.cif.gz','.cif','.gz'));
                my $k = $qid . '%' . $rid;
                my $best = ($tm1<$tm2)?$tm2:$tm1;
                if(($qid ne $rid) && (1 < $nrc)) {
                    $R{$k}{TM} = $best;
                    ##$R{$k}{RC} = sprintf(">>%s \"%-5s gtm1= %8s gtm2= %8s gbest= %8.6f\"\n%s>>%s REFN\n%s//\n",
                    ##             $qpname,$nr,$tm1,$tm2,$best,$qrec,$rpname,$rrec);
                    $R{$k}{RC} = sprintf("%-10s %10s  %-5s gtm1= %8s gtm2= %8s gbest= %8.6f  rmsd= %8s  naln= %6s\n",
                                 $qid,$rid, $nr, $tm1,$tm2,$best, $rmsd, $naln);
               }
            }
            $tm1 = $tm2 = $rmsd = $naln = -1; $trunc = 0;
            $qaln = $raln = $qc = $rc = $rpname = $qrec = $rrec = '';
            $qlen = $rlen = $qen = $ren = $nrc = -1; undef($qst); undef($rst);
        }
        do {$qpname = (split(/\s+/))[0]; undef $qf; next} if($qf);
        do {$nr = $1; next} if(/^(\d+)\.\s*$/);
        do {$rpname = $1; next} if(/^>(\S+)/);
        do {$nrc = $1; next} if(/^\s+Length\s+\(#chains\):\s+Refn\.\s+=\s+\d+\s+\((\d+)\),/);
        if(/^\s+TM-score\s+\(Refn\.\/Query\)\s+=\s+([\d\.]+)\s+\/\s+([\d\.]+),\s+d0\s+\(Refn\.\/Query\)\s+=\s+[\d\.]+\s+\/\s+[\d\.]+,\s+RMSD\s+=\s+([\d\.]+)/) {
            next if (0<$tm1) && (0<$tm2) && (0<$rmsd);
            $tm1 = $2; $tm2 = $1; $rmsd = $3;
            last if($tm1 < $TM1 || $tm2 < $TM2);
            $_ = <IF>;
            if(/Gaps\s+=\s+(\d+)\/(\d+)/) {$naln = $2 - $1;}
            elsif(/Matched\s+=\s+\d+\/(\d+)/) {$naln = $1;}
            elsif(/Identities\s+=\s+\d+\/(\d+)/) {$naln = $1;}
            next;
        }
        if(/^\s+\[\d+\]\s+Chain\/Length:\s+Refn\.\s+=\s+(\S+)\s+\/\s+(\d+),\s+Query\s+=\s+(\S+)\s+\/\s+(\d+)\s+Type:(\S+)/){
            $rctt = $1; $rlentt = $2; $qctt = $3; $qlentt = $4;
            my $vtp = $PROT? ($5 eq 'Protein'): 1;
            ## General case: default parameters imply truncating chains longer than 4001 to 4001;
            ## General case: this can incorrectly increase TM-scores; skip them if any
            $trunc = 1 if $rlentt == 4001;
            if($qaln && $raln && $qst && $rst && $vtp) {
                $qnnb = $qst - 1; $qnne = $qlen - $qen;
                $rnnb = $rst - 1; $rnne = $rlen - $ren;
                $qaln = "X"x$qnnb . $qaln . "X"x$qnne;
                $raln = "-"x$qnnb . $raln . "-"x$qnne;
                $qaln = "-"x$rnnb . $qaln . "-"x$rnne;
                $raln = "X"x$rnnb . $raln . "X"x$rnne;
                $qrec .= ">Chn: $qc $qst-$qen\n$qaln\n";
                $rrec .= ">Chn: $rc $rst-$ren\n$raln\n";
            }
            $rc = $rctt; $rlen = $rlentt; $qc = $qctt; $qlen = $qlentt;
            $qaln = $raln = '';
            $qen = $ren = -1; undef($qst); undef($rst);
            next;
        }
        do {$qaln .= $2; $qen = $3; $qst = $1 unless $qst;} if /^Query:\s+(\d+)\s+(\S+)\s+(\d+)/;
        do {$raln .= $2; $ren = $3; $rst = $1 unless $rst;} if /^Refn.:\s+(\d+)\s+(\S+)\s+(\d+)/;
    }
    close(IF);
    exit(1) if $fail;
}

my $c = 0;
die("ERROR: Failed to open file for writing: $OUTPUT") unless open(OF, '>'.$OUTPUT);
foreach my $k(sort {$R{$b}{TM} <=> $R{$a}{TM}} keys(%R)) {
    last if($COUNT && $COUNT <= $c++);
    print(OF $R{$k}{RC});
}
close(OF);
exit(1) if $fail;
exit(0);

