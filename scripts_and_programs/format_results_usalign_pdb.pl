#!/usr/bin/env perl
BEGIN {$^W=1}

use strict;
use File::Basename;
use Getopt::Long;

my  $MYPROGNAME = basename($0);
my  $usage = <<EOIN;

Format US-align summary results.
(C) 2025 Mindaugas Margelevicius, Vilnius University

Usage:
$MYPROGNAME <options>

Options:

-i <filename>   Input directory of US-align results.

-o <filename>   Formatted output file.

-tm1 <TM-score> Query length-normalized TM-score threshold.

-tm2 <TM-score> Reference length-normalized TM-score threshold.

-n <count>      Number of top-scored alignments to output.

-h              This text.

EOIN

my $INPUT;
my $OUTPUT;
my $COUNT;
my ($TM1,$TM2) = (0,0);
my $fail = 0;

my $result = GetOptions(
               'i=s'      => \$INPUT,
               'o=s'      => \$OUTPUT,
               'tm1=f'    => \$TM1,
               'tm2=f'    => \$TM2,
               'n=i'      => \$COUNT,
               'help|h'   => sub { print $usage; exit(0); }
);

do { print $usage; exit(1); }  unless $result;
do { print STDERR "ERROR: Input file missing or not found.\n"; exit(1); } unless($INPUT && -d $INPUT);
do { print STDERR "ERROR: Output file not specified.\n"; exit(1); } unless($OUTPUT);

opendir(D, $INPUT) or die("ERROR: Failed to open input directory: $INPUT");
my @files = grep { /\.out$/ && -f "$INPUT/$_" } readdir(D);
closedir(D);

my (%R);

foreach my $input(@files)
{
    die("ERROR: Failed to open file: $INPUT/$input") unless open(IF, "$INPUT/$input");
    while(<IF>) {
        last if $fail;
        next if /^#/;
        next unless /^queries/;
        my @a = split(/\s+/);
        if($#a < 10) {
            printf(STDERR "WARNING: line: $_\n");
            next;
        }
        my ($tm1, $tm2, $rmsd, $naln, $nrc) = ($a[2],$a[3],$a[4],$a[10],0);
        my $best = ($tm1<$tm2)?$tm2:$tm1;
        my @qchns = split(/:/,$a[0],-1);
        my @rchns = split(/:/,$a[1],-1);
        do {$nrc++ if length($_)} foreach(@rchns);##filename in $rchns[0]
        my $qid = basename($qchns[0],('.cif.gz','.cif','.gz'));
        my $rid = basename($rchns[0],('.cif.gz','.cif','.gz'));
        my $rec = sprintf("%-10s %10s  tm1= %8s tm2= %8s best= %8.6f  rmsd= %8s  naln= %6s\n",
                  $qid,$rid, $tm1,$tm2,$best, $rmsd, $naln);
        my $k = $qid . '%' . $rid;
        ##NOTE: single-chain structures are not considered:
        if(($qid ne $rid) && (2 < $nrc)) {
            $R{$k}{TM} = $best; $R{$k}{RC} = $rec;
        }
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

