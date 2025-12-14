#!/usr/bin/env perl
BEGIN {$^W=1}

use strict;
use File::Basename;
use Getopt::Long;

## NOTE: all directories and executables must exist!
my $WRKDIR = "/home/mindaugas/projects/data/gtcomplex-benchmark-pdb/tmp_wrk_dir";
my $TMalign ="/home/mindaugas/install/TM-align/TMalign";
my $TMalignRNA ="/home/mindaugas/install/TM-align/TMalign_RNA";
my $TMscore = "/home/mindaugas/install/TM-score--2022-2-27/TMscore_GDT_TS_from_alignment";

my $MYPROGNAME = basename($0);
my $usage = <<EOIN;

Calculate TM-scores and GDT_TS scores for given complex alignments.
(C) 2025 Mindaugas Margelevicius, Vilnius University

Usage:
$MYPROGNAME <options>

Options:

-i <filename>   Input file of formatted complex alignments.

-na             Alignments represent nucleic acids.

-fs             Inspect alternate conformation.

-gdt            Calculate GDT_TS scores instead of TM-scores.

-het            Consider HETATM coordinates.

-from <number>  Process records starting with this number.

-to <number>    Process records up to this number.

-h              This text.

EOIN


my ($INPUT, $NA, $FS, $GDT, $HET, $LAS);
my ($FROM, $TO) = (-1,-1);
my $fail = 0;

my $result = GetOptions(
               'i=s'      => \$INPUT,
               'from=i'   => \$FROM,
               'to=i'     => \$TO,
               'label_asym_id' => sub { $LAS = 1; },
               'na'       => sub { $NA = 1; },
               'fs'       => sub { $FS = 1; },
               'gdt'      => sub { $GDT = 1; },
               'het'      => sub { $HET = 1; },
               'help|h'   => sub { print $usage; exit(0); }
);

$TMalign = $TMalignRNA if $NA;

do { print $usage; exit(1); } unless $result;
do { print STDERR "ERROR: Input file missing or not found.\n"; exit(1); } unless($INPUT && -f $INPUT);
do { print STDERR "ERROR: Working directory not found: $WRKDIR\n"; exit(1); } unless(-d $WRKDIR);
do { print STDERR "ERROR: TMalign executable not found: $TMalign\n"; exit(1); } unless(-x $TMalign);
do { print STDERR "ERROR: TMscore executable not found: $TMscore\n"; exit(1); } unless(-x $TMscore);

$TMalign = $TMscore if $GDT;

open(IF, $INPUT) or die("ERROR: Failed to open input file: $INPUT");

my ($rec, $qsec, $qfile, $rfile, $hitinf) = (-1,0,'','','');
my (@qchns, @rchns,  @qalns, @ralns);

while(<IF>) {
    last if $fail;
    chomp;
    if(/^\/\//) {
        $rec++;
        last if(0 <= $TO && $TO <= $rec);
        if($FROM < 0 || $FROM <= $rec) {
            $fail = 1 unless(ProcessCAlignment($qfile, $rfile, $hitinf, \@qchns, \@rchns, \@qalns, \@ralns));
        }
        $qfile = $rfile = $hitinf = ''; undef($qsec);
        splice(@qchns); splice(@rchns);
        splice(@qalns); splice(@ralns);
        next;
    }
    do {$qfile = $1; $hitinf = $2; $qsec = 1; next} if(/^>>(\S+)\s+[^"]*\s*"([^"]+)"/);
    do {$rfile = $1; $qsec = 0; next} if(/^>>(\S+)\s+REFN/);
    if(/^>Chn:\s+(\S+)/) {
        push @qchns, $1 if $qsec;
        push @rchns, $1 unless $qsec;
        next;
    }
    push @qalns, $_ if $qsec;
    push @ralns, $_ unless $qsec;
}

close(IF);
exit(1) if $fail;
exit(0);

## -------------------------------------------------------------------

sub ProcessCAlignment
{
    my ($qfile, $rfile, $hitinf, $rqchns, $rrchns, $rqalns, $rralns) = @_;
    my $qnameorg = basename($qfile);
    my $rnameorg = basename($rfile);
    my $qname = $qnameorg; $qname =~ s/\..*$//;
    my $rname = $rnameorg; $rname =~ s/\..*$//;
    my $qzped = ($qnameorg =~ /\.gz$/);
    my $rzped = ($rnameorg =~ /\.gz$/);
    my $qdfile = $qfile; do {$qdfile = $qnameorg; $qdfile =~ s/\.gz$//; $qdfile = "$WRKDIR/${qname}_${rname}_${qdfile}"} if $qzped;
    my $rdfile = $rfile; do {$rdfile = $rnameorg; $rdfile =~ s/\.gz$//; $rdfile = "$WRKDIR/${qname}_${rname}_${rdfile}"} if $rzped;
    do {print(STDERR "ERROR: Empty query filename: $qfile\n"); return 0} unless $qname;
    do {print(STDERR "ERROR: Empty refn. filename: $rfile\n"); return 0} unless $rname;
    do {print(STDERR "ERROR: Invalid query ftype: $qfile\n"); return 0} unless($qnameorg =~ /\.cif(?:\.gz)?$/);
    do {print(STDERR "ERROR: Invalid refn. ftype: $rfile\n"); return 0} unless($rnameorg =~ /\.cif(?:\.gz)?$/);
    do {print(STDERR "ERROR: Inconsistent #chains: $qfile <> $rfile\n"); return 0} unless $#$rqchns == $#$rrchns;
    do {print(STDERR "ERROR: Inconsistent #algns.: $qfile <> $rfile\n"); return 0} unless $#$rqalns == $#$rralns;
    do {print(STDERR "ERROR: No alignments: $qfile <> $rfile\n"); return 0} if $#$rqalns < 0;
    do {print(STDERR "ERROR: No chains: $qfile <> $rfile\n"); return 0} if $#$rqchns < 0;
    my $qcmd = "gunzip -c $qfile >$qdfile";
    my $rcmd = "gunzip -c $rfile >$rdfile";
    if($qzped && system($qcmd) != 0) {
        print(STDERR "ERROR: Failed to execute: $qcmd\n");
        return 0;
    }
    if($rzped && system($rcmd) != 0) {
        print(STDERR "ERROR: Failed to execute: $rcmd\n");
        return 0;
    }
    return 0 unless(ProcessCAlignmentCif($qname, $rname,  $qdfile, $rdfile, $hitinf, $rqchns, $rrchns, $rqalns, $rralns));
    unlink($qdfile) if($qzped && ($qdfile cmp $qfile));
    unlink($rdfile) if($rzped && ($rdfile cmp $rfile));
    return 1;
}

## -------------------------------------------------------------------

sub ProcessCAlignmentCif
{
    my ($qname, $rname,  $qdfile, $rdfile, $hitinf, $rqchns, $rrchns, $rqalns, $rralns) = @_;
    my $locqryfile = "$WRKDIR/${qname}_${rname}_qry.cif";
    my $locrfnfile = "$WRKDIR/${qname}_${rname}_rfn.cif";
    my $alnfile = "$WRKDIR/${qname}_${rname}.aln";
    my $tmfile = "$WRKDIR/${qname}_${rname}.tm";
    return 0 unless(GetOrderedCStructure($qdfile, $rqchns, $locqryfile));
    return 0 unless(GetOrderedCStructure($rdfile, $rrchns, $locrfnfile));
    return 0 unless(RunTMalign($qname, $rname,  $locqryfile, $locrfnfile, $alnfile, $tmfile,  $hitinf, $rqchns, $rrchns, $rqalns, $rralns));
    return 1;
}

## -------------------------------------------------------------------

sub RunTMalign
{
    my ($qname, $rname, $qryfile, $rfnfile, $alnfile, $tmfile, $hitinf, $rqchns, $rrchns, $rqalns, $rralns) = @_;
    my ($gdt1, $gdt2, $tm1, $tm2, $rmsd) = (-1,-1,-1,-1,-1);
    my ($qaln, $raln) = ('','');

    unless(open(AF, ">$alnfile")) {
        print(STDERR "ERROR: Failed to open file for writing: $alnfile\n");
        return 0;
    }
    print(AF ">$qname "); print(AF " $_") foreach(@$rqchns); print(AF "\n");
    do {print(AF $_); $qaln .= uc($_)} foreach(@$rqalns); print(AF "\n");
    print(AF ">$rname "); print(AF " $_") foreach(@$rrchns); print(AF "\n");
    do {print(AF $_); $raln .= uc($_)} foreach(@$rralns); print(AF "\n");
    close(AF);

    my $strprn;
    my $cmdline = "$TMalign  $qryfile $rfnfile -ter 1  -I $alnfile";
    $cmdline .= " -mol RNA" if $NA;
    $cmdline .= " -het 1" if $HET;
    $cmdline .= " >$tmfile";

    if(system($cmdline) != 0) {
        print(STDERR "ERROR: Failed to execute: $cmdline\n");
        return 0;
    }

    unless(open(T, $tmfile)) {
        print(STDERR "ERROR: Failed to open file: $tmfile\n");
        return 0;
    }

    while(<T>) {
        if($GDT) {
            $gdt1 = $1 if /^\[1\]\s+GDT-TS-score=\s+(\S+)\s+/;
            $gdt2 = $1 if /^\[2\]\s+GDT-TS-score=\s+(\S+)\s+/;
            last if /^\(":" denotes the residue pairs/;
        } else {
            $rmsd = $1 if /^Aligned\s+length=\s+\d+,\s+RMSD=\s+([\d\.]+),/;
            $tm1 = $1 if /^TM\-score=\s+(\S+)\s+\(if normalized by length of Chain_1/;
            $tm2 = $1 if /^TM\-score=\s+(\S+)\s+\(if normalized by length of Chain_2/;
            last if /^\(":" denotes residue pairs/;
        }
    }

    my $tmqaln = <T>; my $tmraln = <T>; $tmraln = <T>; chomp($tmqaln); chomp($tmraln);
    close(T);

    if($GDT) {
        $strprn = sprintf("%-10s %10s  %s  gdt1= %8s gdt2= %8s best= %8.6f\n",
                  $qname,$rname, $hitinf, $gdt1,$gdt2,($gdt1<$gdt2)?$gdt2:$gdt1);
    } else {
        $strprn = sprintf("%-10s %10s  %s  tm1= %8s tm2= %8s best= %8.6f  rmsd= %8s\n",
                  $qname,$rname, $hitinf, $tm1,$tm2,($tm1<$tm2)?$tm2:$tm1, $rmsd);
    }
    syswrite(STDOUT, $strprn);

    my $cons = 0;

    $tmqaln = substr($tmqaln, 0, length($qaln)) if length($qaln) < length($tmqaln);
    $tmraln = substr($tmraln, 0, length($raln)) if length($raln) < length($tmraln);

    if(length($tmqaln) == length($qaln) && length($tmraln) == length($raln))
    {
        my (@qpos, @rpos, @tqpos, @trpos);
        push @qpos, $-[0] while($qaln=~/X/gi);
        push @rpos, $-[0] while($raln=~/X/gi);
        push @tqpos, $-[0] while($tmqaln=~/X/gi);
        push @trpos, $-[0] while($tmraln=~/X/gi);
        do {substr($tmqaln,$_,1) = "X" if(substr($tmqaln,$_,1) ne "-")} foreach(@qpos);
        do {substr($tmraln,$_,1) = "X" if(substr($tmraln,$_,1) ne "-")} foreach(@rpos);
        do {substr($qaln,$_,1) = "X" if(substr($qaln,$_,1) ne "-")} foreach(@tqpos);
        do {substr($raln,$_,1) = "X" if(substr($raln,$_,1) ne "-")} foreach(@trpos);
        ##NOTE: equivalent gaps in sequences can be differently positioned by TM-align;
        ##NOTE: mask deletions and insertions:
        splice(@qpos); splice(@rpos); splice(@tqpos); splice(@trpos);
        push @qpos, $-[0] while($qaln=~/-/gi);
        push @rpos, $-[0] while($raln=~/-/gi);
        push @tqpos, $-[0] while($tmqaln=~/-/gi);
        push @trpos, $-[0] while($tmraln=~/-/gi);
        do {substr($qaln,$_,1) = "m"; substr($raln,$_,1) = "m"} foreach(@qpos);
        do {substr($raln,$_,1) = "m"; substr($qaln,$_,1) = "m"} foreach(@rpos);
        do {substr($tmqaln,$_,1) = "m"; substr($tmraln,$_,1) = "m"} foreach(@tqpos);
        do {substr($tmraln,$_,1) = "m"; substr($tmqaln,$_,1) = "m"} foreach(@trpos);
        if($tmqaln eq $qaln && $tmraln eq $raln) {
            unlink($qryfile, $rfnfile, $alnfile, $tmfile);
            $cons = 1;
        }
##        else {print"$qaln\n\n$raln\n\n\n$tmqaln\n\n$tmraln\n"} ##
    }

    print(STDERR "WARNING: Inconsistent alignments: $qname vs $rname\n") unless($cons);

    return 1;
}

## -------------------------------------------------------------------

sub GetOrderedCStructure
{
    my ($inputfile, $rchains, $outputfile) = @_;
    my ($f,$fatom,$falti,$flsid,$fasym,$flasm,$fmodn,$fseqi,$sctatom,$mod1id) = (0,-1,-1,-1,-1,-1,-1,-1,0,'');
    my (%str, @gen);
    my ($prevalti,$prevlasm,$prevasym,$prevlsid,$prevseqi, $nlasm,$fail) = ('','','','','',0,0);

    unless(open(IN, $inputfile)) {
        print(STDERR "ERROR: Failed to open structure file: $inputfile\n");
        return 0;
    }
    while(<IN>) {
        do {push(@gen, "$_#\nloop_\n"); next} if /^data/;
        if(/^_atom_site\./) {
            $fmodn = $f if /^_atom_site\.pdbx_PDB_model_num/;
            $fatom = $f if /^_atom_site\.label_atom_id/;
            $falti = $f if /^_atom_site\.label_alt_id/;
            $flsid = $f if /^_atom_site\.label_seq_id/;
            $flasm = $f if /^_atom_site\.label_asym_id/;
            $fasym = $f if /^_atom_site\.label_asym_id/ && $fasym < 0;
            $fasym = $f if /^_atom_site\.auth_asym_id/;
            $fseqi = $f if /^_atom_site\.auth_seq_id/;
            push(@gen, $_);
            $f++;
            next;
        }
        if(/^(?:ATOM|HETATM)\s+\d+/ && (0 <= $fmodn)) {
            $sctatom = 1;
            my @a = split(/\s+/);
            if($fmodn < 0 || $#a < $fmodn) {
                print(STDERR "ERROR: Invalid model number field in structure file: $inputfile\n");
                $fail = 1; last;
            }
            if($fasym < 0) {
                print(STDERR "ERROR: Chain field undetermined in structure file: $inputfile\n");
                $fail = 1; last;
            }
            if($#a < $fasym) {
                print(STDERR "ERROR: Chain field out of bounds in structure file: $inputfile\n");
                $fail = 1; last;
            }
            if($NA) {next unless( ($a[$fatom] =~ /C3'/) );}
            else {next unless( ($a[$fatom] eq 'CA') );}##&& (($a[$falti] eq '.') || ($a[$falti] eq 'A')) );
            next
                if($FS && ($a[$falti] ne $prevalti) && ($a[$flasm] eq $prevlasm) && 
                          ($a[$fasym] eq $prevasym) && ($a[$flsid] eq $prevlsid) && 
                          ($a[$fseqi] eq $prevseqi) && ($mod1id eq $a[$fmodn]));
            ##NOTE: foldseek processes all CA atoms; change label_alt_id for TM-align to process them too:
            $_ =~ s/^((?:ATOM|HETATM)\s+\d+\s+C\s+CA\s+)\S/$1\./ if( $FS && ($a[$falti] ne '.') && ($a[$falti] ne 'A') && ($a[$fseqi] ne $prevseqi) );
            last if $mod1id && ($mod1id ne $a[$fmodn]);
            $mod1id = $a[$fmodn] unless $mod1id;
            ##
            $prevlasm = $a[$flasm] unless $prevlasm;
            if(($a[$flasm] ne $prevlasm) || ($a[$fasym] ne $prevasym)) {
                pop(@{$str{ $prevasym }}) if(($nlasm < 2) && $FS && $HET);
                $nlasm = 0;
            }
            ##
            push(@{$str{ $a[$fasym] }}, $_);
            $prevalti = $a[$falti];
            $prevasym = $a[$fasym];
            $prevlasm = $a[$flasm];
            $prevlsid = $a[$flsid];
            $prevseqi = $a[$fseqi];
            $nlasm++;
        }
        if(/^#/ && $sctatom) {
            pop(@{$str{ $prevasym }}) if(($nlasm < 2) && $FS && $HET);
            last;
        }
    }
    close(IN);
    return 0 if $fail;

    foreach my $ch(@$rchains) {
        unless(exists $str{$ch}) {
            print(STDERR "WARNING: Chain '$ch' not found in structure file: $inputfile\n");
            ##return 0;
        }
    }
    unless(open(OU, ">$outputfile")) {
        print(STDERR "ERROR: Failed to open file for writing: $outputfile\n");
        return 0;
    }
    print(OU @gen);
    do {print(OU @{$str{$_}}) if(exists $str{$_})} foreach(@$rchains);
    foreach my $ch(keys %str) { print(OU @{$str{$ch}}) unless scalar grep(/^$ch$/,@$rchains); }
    print(OU "#\n");
    close(OU);
    return 1;
}

