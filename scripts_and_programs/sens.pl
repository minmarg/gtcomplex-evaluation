#!/usr/bin/env perl
BEGIN {$^W=1}

use strict;
use File::Basename;
use Getopt::Long;

my $MYPROGNAME = basename($0);
my $usage = <<EOIN;

Calculate sensitivity for each query (at most n TPs).
(C) 2026 Mindaugas Margelevicius, Vilnius University

Usage:
$MYPROGNAME <options>

Options:

-i <filename>   Input file of processed hits.

-o <filename>   Output file.

-qf <number>    Column number (1-based) for query id.

-rf <number>    Column number for reference id.

-mf <number>    Column number for similarity metric.

-sf <number>    Column number for ranking metric.

-tm <threshold> TM-score threshold of significant similarity.
               Default= 0.5

-top <number>   Number of top hits per query to analyze.
               Default= 5

-srta           Sort hits in ascending order.

-h              This text.

EOIN


my ($INPUT, $OUTPUT, $QF, $RF, $MF, $SF);
my ($fail, $DSC, $TM, $TOP) = (0,1,0.5,5);

GetOptions(
    'i=s'      => \$INPUT,
    'o=s'      => \$OUTPUT,
    'qf=i'     => \$QF,
    'rf=i'     => \$RF,
    'mf=i'     => \$MF,
    'sf=i'     => \$SF,
    'tm=f'     => \$TM,
    'top=i'    => \$TOP,
    'srta'     => sub {$DSC = 0},
    'help|h'   => sub {print $usage; exit(0);}
) or die $usage;

die "ERROR: Input file missing or not found." unless($INPUT && -f $INPUT);
die "ERROR: Output file not specified." unless($OUTPUT);

die "ERROR: Query id field invalid or not specified." unless($QF && $QF > 0);
die "ERROR: Reference id field invalid or not specified." unless($RF && $RF > 0);
die "ERROR: Similarity metric field invalid or not specified." unless($MF && $MF > 0);
die "ERROR: Ranking metric field invalid or not specified." unless($SF && $SF > 0);
die "ERROR: Invalid TM-score threshold." unless(0 < $TM && $TM <= 1.0);
die "ERROR: Invalid #top hits per query." unless(0 < $TOP);

open(IF, $INPUT) or die("ERROR: Failed to open input file: $INPUT");

my ($qry, $rfn, $msr, $crt, $ndx);
my (@a, @qrs, @rfs, @mss, @cvs, @nds);
my (%Queries, %Sens, %TPC, %Res);

while(<IF>) {
  chomp;
  @a = split(/\s+/);
  if($#a < $QF-1 || $#a < $RF-1 || $#a < $MF-1 || $#a < $SF-1) {
      close(IF);
      die("ERROR: Column number specified exceeds #fields in input file.");
  }
  $qry = $a[$QF-1]; $rfn = $a[$RF-1]; $msr = $a[$MF-1]; $crt = $a[$SF-1];
  push @qrs, $qry; push @rfs, $rfn; push @mss, $msr; push @cvs, $crt;
}

close(IF);

if($DSC) {
    @nds=sort{$cvs[$b]<=>$cvs[$a]} 0..$#cvs;
} else {
    @nds=sort{$cvs[$a]<=>$cvs[$b]} 0..$#cvs;
}

for(my $i = 0; $i <= $#nds; $i++) {
    $ndx = $nds[$i];
    $qry = $qrs[$ndx]; $rfn = $rfs[$ndx]; $msr = $mss[$ndx];
    $Queries{$qry}++;
    next if $qry eq $rfn;
    next if $msr < $TM;
    next if(exists $TPC{$qry} && $TPC{$qry} >= $TOP);
    $Sens{$qry} += $msr;
    $TPC{$qry}++;
}

my $nqrs = scalar(keys %Queries);

foreach my $q(keys %Queries) {
    my $rectn = 0;
    my $sens = ((exists $Sens{$q})? $Sens{$q}: 0);
    ## theoretical max value for $TOP hits is $TOP as max TM-score = 1:
    $rectn = $sens / $TOP;
    my $line = sprintf("%-30s  %6.4f  %6.4f  %5d", $q, $rectn, $sens, $nqrs);
    $Res{$line} = $rectn;
}

open(OF, ">$OUTPUT") or die("ERROR: Failed to open file for writing: $OUTPUT");
printf(OF "%s\n",$_) foreach (sort{$Res{$b}<=>$Res{$a}} keys %Res);
close(OF);

