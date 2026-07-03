#!/usr/bin/env perl
BEGIN {$^W=1}

use strict;
use File::Basename;
use Getopt::Long;

my  $MYPROGNAME = basename($0);
my  $usage = <<EOIN;

Format Foldseek-multimer results into a general format of complex alignments.
(C) 2025 Mindaugas Margelevicius, Vilnius University

Usage:
$MYPROGNAME <options>

Options:

-i <filename>   Input filename of results. The results file with _report
                added to the filename has to be accessible too.

-o <filename>   Formatted output file.

-c <filename>   Optional file listing the number of chains of complexes.

-qd <direcotry> Directory of query structures.

-rd <direcotry> Directory of reference structures.

-qsfx <suffix>  Suffix to add to query filenames (Default= ".cif").

-rsfx <suffix>  Suffix to add to reference filenames (Default= ".cif").

-tm1 <TM-score> Query length-normalized TM-score threshold.

-tm2 <TM-score> Reference length-normalized TM-score threshold.

-n <count>      Number of top-scored alignments to output.

-h              This text.

EOIN

my $INPUT1;
my $INPUT2;
my $CHFILE;
my $OUTPUT;
my $COUNT;
my ($QDIR, $RDIR) = ('','');
my ($QSFX, $RSFX) = ('.cif','.cif');
my ($TM1,$TM2) = (0,0);
my ($c, $fail) = (0,0);
my %CX;

my $result = GetOptions(
               'i=s'      => \$INPUT1,
               'o=s'      => \$OUTPUT,
               'c=s'      => \$CHFILE,
               'qd=s'     => \$QDIR,
               'rd=s'     => \$RDIR,
               'qsfx=s'   => \$QSFX,
               'rsfx=s'   => \$RSFX,
               'tm1=f'    => \$TM1,
               'tm2=f'    => \$TM2,
               'n=i'      => \$COUNT,
               'help|h'   => sub { print $usage; exit(0); }
);

do { print $usage; exit(1); }  unless $result;
do { print STDERR "ERROR: Input file missing or not found.\n"; exit(1); } unless($INPUT1 && -f $INPUT1);
$INPUT2 = $INPUT1 . '_report';
do { print STDERR "ERROR: Input _report file missing or not found.\n"; exit(1); } unless($INPUT2 && -f $INPUT2);
do { print STDERR "ERROR: Output file not specified.\n"; exit(1); } unless($OUTPUT);



if($CHFILE && open(CF, $CHFILE)) {
    while(<CF>) {
        $CX{$1} = $2 if /^\s*\d+.+(.{4})\.cif\.gz\s+\(M:\d+\)\s+[\d\.]+\s+[\d\.]+\s+[\d\.]+\s+\d+\s+\d+\s+\d+%\s+\d+\s+(\d+)\s+(\d+)\s*$/;
    }
    close(CF);
}



open(IF2, $INPUT2) or die("ERROR: Failed to open input _report file: $INPUT2");

my (%H);

while(<IF2>) {
    my @a = split(/\s+/);
    next if($#a < 5);
    next unless(($a[4] =~ /^[\.\deE\-\+]+$/) && ($a[5] =~ /^[\.\deE\-\+]+$/));
    ##NOTE: there are 8 structures in the PDB used, which starts with a model number other than 1;
    ##NOTE: among foldseek-multimer PDB results, there is only 1 insignificant hit to these models 
    ##NOTE: (1avo vs. 1ezd_MODEL_35: 0.04709 0.25452), which is, anyway, ignored as a single-chain structure;
    if($a[1] =~ /MODEL_(\d+)/) {next if $1 ne '1'}
    ##NOTE: all tests include PDB structures;
    next if(substr($a[0],0,4) eq substr($a[1],0,4));
    ##NOTE: single-chain structures are not considered:
    next if((exists $CX{substr($a[1],0,4)}) && ($CX{substr($a[1],0,4)} < 2));
    my $k = $a[0] . '%' . $a[1];
    my $s = ($a[4] < $a[5])? $a[5]: $a[4];
    unless(exists $H{$k} && $s <= $H{$k}{TM}) {
        my @c1 = split(/,/,$a[2]);
        my @c2 = split(/,/,$a[3]);
        if($#c1 != $#c2) {
            print(STDERR "WARNING: Inconsistent chain mapping: $k\n");
            next;
        }
        $H{$k}{TM} = $s;
        @{$H{$k}{C1}} = @c1;
        @{$H{$k}{C2}} = @c2;
        $H{$k}{T1} = $a[4];
        $H{$k}{T2} = $a[5];
    }
}

close(IF2);

open(IF1, $INPUT1) or die("ERROR: Failed to open input file: $INPUT1");

while(<IF1>) {
    last if $fail;
    chomp;
    my ($qname, $rname, $qc, $rc) = ('','','','');
    my @a = split(/\s+/);
    if($a[0] =~ /^(\S+)_([^\s_]+)$/) {$qname = $1; $qc = $2}
    if($a[1] =~ /^(\S+)_([^\s_]+)$/) {$rname = $1; $rc = $2}
    my $k = $qname . '%' . $rname;
    if(exists $H{$k}) {
        my $f = 0;
        for(my $i = 0; $i <= $#{$H{$k}{C1}}; $i++) {
            do {$f = 1; last} if(${$H{$k}{C1}}[$i] eq $qc) && (${$H{$k}{C2}}[$i] eq $rc);
        }
        next unless $f;
        next if exists $H{$k}{QR}{$qc};
        my ($cheval, $chbits, $chqtm, $chttm, $chrmsd) = ($a[2], $a[3], $a[4], $a[5], $a[7]);
        my ($qst, $qen, $qlen,  $rst, $ren, $rlen) = ($a[13], $a[14], $a[15], $a[16], $a[17], $a[18]);
        my ($qaln, $raln) = ($a[19], $a[20]);
        my $qnnb = $qst - 1; my $qnne = $qlen - $qen;
        my $rnnb = $rst - 1; my $rnne = $rlen - $ren;
        $qaln = "X"x$qnnb . $qaln . "X"x$qnne;
        $raln = "-"x$qnnb . $raln . "-"x$qnne;
        $qaln = "-"x$rnnb . $qaln . "-"x$rnne;
        $raln = "X"x$rnnb . $raln . "X"x$rnne;
        $H{$k}{QR}{$qc} = ">Chn: $qc $qst-$qen E= $cheval bits= $chbits qTM= $chqtm tTM= $chttm rmsd= $chrmsd\n$qaln\n";
        $H{$k}{RF}{$qc} = ">Chn: $rc $rst-$ren\n$raln\n";
    }
}

close(IF1);

open(OF, '>'.$OUTPUT) or die("ERROR: Failed to open file for writing: $OUTPUT");

foreach my $k(sort {$H{$b}{TM} <=> $H{$a}{TM}} keys(%H)) {
    my ($qname, $rname) = ('','');
    my ($ftm1, $ftm2) = ($H{$k}{T1}, $H{$k}{T2});
    if($k =~ /^([^%]+)%([^%]+)$/) {$qname = $1; $rname = $2;}
    next if($ftm1 < $TM1 || $ftm2 < $TM2);
    my @qcs = keys %{$H{$k}{QR}};
    next if $#qcs < 0;
    printf(OF ">>%s \"ftm1= %8s ftm2= %8s fbest= %8.6f\"\n","$QDIR/" . $qname . $QSFX,$ftm1,$ftm2,($ftm1<$ftm2)?$ftm2:$ftm1);
    printf(OF $H{$k}{QR}{$_}) foreach(@qcs);
    $rname = substr($rname,0,4) if $RDIR =~ /mmCIF\/*$/; ##
    $rname = substr($rname,1,2) . '/' . $rname if $RDIR =~ /mmCIF\/*$/;
    printf(OF ">>%s REFN\n","$RDIR/" . $rname . $RSFX);
    printf(OF $H{$k}{RF}{$_}) foreach(@qcs);
    printf(OF "//\n");
    last if($COUNT && $COUNT <= $c++);
}

close(OF);
exit(1) if $fail;
exit(0);

