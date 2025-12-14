#!/usr/bin/env perl
BEGIN {$^W=1}

use strict;
use File::Basename;
use Getopt::Long;

my  $MYPROGNAME = basename($0);
my  $usage = <<EOIN;

Summarize US-align results.
(C) 2025 Mindaugas Margelevicius, Vilnius University

Usage:
$MYPROGNAME <options>

Options:

-i <filename>   Input directory of US-align results.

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

my ($qf, $qpname, $rpname,  $qch, $rch,  $qst, $qen, $rst, $ren);
my ($qrec, $rrec,  $qaln, $raln, $nr) = ('','','','','');
my ($tm1, $tm2, $rmsd, $naln) = (-1,-1,-1,-1);
my ($qc, $rc, $qctt, $rctt,  $qlen, $rlen, $qlentt, $rlentt,  $qnnb, $rnnb, $qnne, $rnne);
my (@qchns,@rchns);
my (%R);

foreach my $input(@files)
{
    die("ERROR: Failed to open file: $INPUT/$input") unless open(IF, "$INPUT/$input");
    while(<IF>) {
        last if $fail;
        chomp;
        if(/^Name\s+of\s+Structure_1:\s+(\S+)/) {
            @qchns = split(/:/,$1,-1); next;
        }
        if(/^Name\s+of\s+Structure_2:\s+(\S+)/) {
            @rchns = split(/:/,$1,-1); next;
        }
        if(/^Aligned\s+length=\s+(\d+),\s+RMSD=\s+([\d\.]+),/) {
            $naln = $1; $rmsd = $2; next;
        }
        if(/^TM\-score=\s+([\d\.]+)\s+\(normalized\s+by\s+length\s+of\s+Structure_1:/) {
            $tm1 = $1; next;
        }
        if(/^TM\-score=\s+([\d\.]+)\s+\(normalized\s+by\s+length\s+of\s+Structure_2:/) {
            $tm2 = $1; next;
        }
        if(/^\(":"\s+denotes\s+residue\s+pairs\s+of\s+d/) {
            my $qstr = <IF>;
            my $rstr = <IF>; $rstr = <IF>;
            my @qalns = split(/\*/,$qstr,-1);
            my @ralns = split(/\*/,$rstr,-1);
            my $best = ($tm1<$tm2)?$tm2:$tm1;
            if($TM1 <= $tm1 && $TM2 <= $tm2) {
                my($rec, $nrc, $nn) = ('',0,0);

                ##$rec .= sprintf(">>%s \"tm1= %8s tm2= %8s best= %8.6f rmsd= %s\"\n",$qchns[0],$tm1,$tm2,$best,$rmsd);
                for(my $i = 1; $i <= $#qchns; $i++) {
                    next unless(length($qchns[$i]) && length($rchns[$i]) && $qalns[$i-1] && $ralns[$i-1]);
                    next if($PROT && ($qalns[$i-1] =~ /[a-z]/) && ($ralns[$i-1] =~ /[a-z]/));
                ##    $rec .= sprintf(">Chn: %s\n%s\n",$qchns[$i],$qalns[$i-1]);
                }
                ##$rec .= sprintf(">>%s REFN\n",$rchns[0]);
                for(my $i = 1; $i <= $#qchns; $i++) {
                    next unless(length($qchns[$i]) && length($rchns[$i]) && $qalns[$i-1] && $ralns[$i-1]);
                    next if($PROT && ($qalns[$i-1] =~ /[a-z]/) && ($ralns[$i-1] =~ /[a-z]/));
                ##    $rec .= sprintf(">Chn: %s\n%s\n",$rchns[$i],$ralns[$i-1]);
                    $nn++;
                }
                do {$nrc++ if length($_)} foreach(@rchns);##filename in $rchns[0]
                ##$rec .= sprintf("//\n");

                my $qid = basename($qchns[0],('.cif.gz','.cif','.gz'));
                my $rid = basename($rchns[0],('.cif.gz','.cif','.gz'));
                my $k = $qid . '%' . $rid;
                ##
                $rec = sprintf("%-10s %10s  tm1= %8s tm2= %8s best= %8.6f  rmsd= %8s  naln= %6s\n",
                    $qid,$rid, $tm1,$tm2,$best, $rmsd, $naln);
                ##
                ##NOTE: single-chain structures are not considered:
                if(($qid ne $rid) && (0 < $nn) && (2 < $nrc)) {
                    $R{$k}{TM} = $best; $R{$k}{RC} = $rec;
                }
            }
            splice(@qchns); splice(@rchns);
            $tm1 = $tm2 = $rmsd = $naln = -1;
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

