#!/bin/bash
name=$(basename $0 .sh)
## PARAMS
WIDTH=7.08; HEIGHT=1.8
output="${name}"
export GTC0="gtcomplex_pre04_speed0_asm.processed.out"
export GTC9="gtcomplex_pre04_speed9_asm.processed.out"
export GTC16="gtcomplex_pre04_speed16_asm.processed.out"
export USalign="usalign_refn2100_asm.processed_gdt.out"
export FSMM="foldseek_refn2100_asm_protein.processed.out"
export FSMMTM="foldseek_refn2100_asm_protein_type1.processed.out"
TMPDATFILE=calscat.dat
perl -e '
open(F,"../$ENV{GTC0}") or die "ERROR: $ENV{GTC0}";
while(<F>){@a = split(/\s+/); $H{"$a[0]__$a[1]"}{GTC0} = $a[14];} close(F);
open(F,"../$ENV{GTC9}") or die "ERROR: $ENV{GTC9}";
while(<F>){@a = split(/\s+/); $H{"$a[0]__$a[1]"}{GTC9} = $a[14];} close(F);
open(F,"../$ENV{GTC16}") or die "ERROR: $ENV{GTC16}";
while(<F>){@a = split(/\s+/); $H{"$a[0]__$a[1]"}{GTC16} = $a[14];} close(F);
open(F,"../$ENV{USalign}") or die "ERROR: $ENV{USalign}";
while(<F>){@a = split(/\s+/); $H{"$a[0]__$a[1]"}{USAL} = $a[7];} close(F);
open(F,"../$ENV{FSMM}") or die "ERROR: $ENV{FSMM}";
while(<F>){@a = split(/\s+/); $H{"$a[0]__$a[1]"}{FSMM} = $a[13];} close(F);
open(F,"../$ENV{FSMMTM}") or die "ERROR: $ENV{FSMMTM}";
while(<F>){@a = split(/\s+/); $H{"$a[0]__$a[1]"}{FSMMTM} = $a[13];} close(F);
foreach $k(keys %H) {
  next unless exists $H{$k}{GTC0};
  next unless exists $H{$k}{GTC9};
  next unless exists $H{$k}{GTC16};
  next unless exists $H{$k}{USAL};
  next unless exists $H{$k}{FSMM};
  next unless exists $H{$k}{FSMMTM};
  printf("%-16s %10s %10s %10s %10s %10s %10s\n",$k,$H{$k}{GTC0},$H{$k}{GTC9},$H{$k}{GTC16},$H{$k}{USAL},$H{$k}{FSMM},$H{$k}{FSMMTM});
}' >${TMPDATFILE}
Rtext="
library(ggplot2);
library(scales);
library(gridExtra);
##pdf('${output}.pdf',family='sans',width=3,height=3,pointsize=1);
Dlst <- scan('${TMPDATFILE}',comment.char='#',what=list(name=character(),gtc0=double(),gtc9=double(),gtc16=double(),usal=double(),fsmm=double(),fsmmtm=double()));
N <- length(Dlst\$name); N
colors <- rep('steelblue', N);

gtc0sum <- sprintf('%.2f',sum(Dlst\$gtc0));
gtc9sum <- sprintf('%.2f',sum(Dlst\$gtc9));
gtc16sum <- sprintf('%.2f',sum(Dlst\$gtc16));
usalsum <- sprintf('%.2f',sum(Dlst\$usal));
fsmmsum <- sprintf('%.2f',sum(Dlst\$fsmm));
fsmmtmsum <- sprintf('%.2f',sum(Dlst\$fsmmtm));

annsize <- 2.0;

df <- data.frame(gtc0=Dlst\$gtc0,gtc9=Dlst\$gtc9,gtc16=Dlst\$gtc16,usal=Dlst\$usal,fsmm=Dlst\$fsmm,fsmmtm=Dlst\$fsmmtm,name=Dlst\$name,cols=colors);

P1 <- ggplot(data=df, mapping=aes(x=gtc9, y=gtc0)) +
  ggtitle('') +
  theme_bw() +
  theme(legend.position = 'none', axis.text=element_text(size=7), axis.title=element_text(size=7)) +
  geom_abline(intercept=0, size=0.1) +
  geom_point(stat='identity', shape=21, size=1.0, color='black', stroke=0.2, fill=colors, alpha=0.5) +
  annotate('text', x=-Inf, y=Inf, hjust=-0.05, vjust=1.8, label=bquote(Sigma ~ ' TM = ' ~ .(gtc0sum)), size=annsize) +
  annotate('text', x=Inf, y=-Inf, hjust=1.02, vjust=-0.5, label=bquote(Sigma ~ ' TM = ' ~ .(gtc9sum)), size=annsize) +
##  scale_x_continuous(limits = c(0.2, 1.0)) +
  labs(x = 'GTcomplex --speed=9', y = 'GTcomplex --speed=0')

P2 <- ggplot(data=df, mapping=aes(x=gtc16, y=gtc0)) +
  ggtitle('') +
  theme_bw() +
  theme(legend.position = 'none', axis.text=element_text(size=7), axis.title=element_text(size=7)) +
  geom_abline(intercept=0, size=0.1) +
  geom_point(stat='identity', shape=21, size=1.0, color='black', stroke=0.2, fill=colors, alpha=0.5) +
  annotate('text', x=-Inf, y=Inf, hjust=-0.05, vjust=1.8, label=bquote(Sigma ~ ' TM = ' ~ .(gtc0sum)), size=annsize) +
  annotate('text', x=Inf, y=-Inf, hjust=1.02, vjust=-0.5, label=bquote(Sigma ~ ' TM = ' ~ .(gtc16sum)), size=annsize) +
##  scale_x_continuous(limits = c(0.2, 1.0)) +
  labs(x = 'GTcomplex --speed=16', y = '') ##'GTcomplex --speed=0')

P3 <- ggplot(data=df, mapping=aes(x=usal, y=gtc0)) +
  ggtitle('') +
  theme_bw() +
  theme(legend.position = 'none', axis.text=element_text(size=7), axis.title=element_text(size=7)) +
  geom_abline(intercept=0, size=0.1) +
  geom_point(stat='identity', shape=21, size=1.0, color='black', stroke=0.2, fill=colors, alpha=0.5) +
  annotate('text', x=-Inf, y=Inf, hjust=-0.05, vjust=1.8, label=bquote(Sigma ~ ' TM = ' ~ .(gtc0sum)), size=annsize) +
  annotate('text', x=Inf, y=-Inf, hjust=1.02, vjust=-0.5, label=bquote(Sigma ~ ' TM = ' ~ .(usalsum)), size=annsize) +
##  scale_x_continuous(limits = c(0.2, 1.0)) +
  labs(x = 'US-align', y = '') ##'GTcomplex --speed=0')

P4 <- ggplot(data=df, mapping=aes(x=fsmm, y=gtc0)) +
  ggtitle('') +
  theme_bw() +
  theme(legend.position = 'none', axis.text=element_text(size=7), axis.title=element_text(size=7)) +##, axis.title.x = element_text(hjust=0.0)) +
  geom_abline(intercept=0, size=0.1) +
  geom_point(stat='identity', shape=21, size=1.0, color='black', stroke=0.2, fill=colors, alpha=0.5) +
  annotate('text', x=-Inf, y=Inf, hjust=-0.05, vjust=1.8, label=bquote(Sigma ~ ' TM = ' ~ .(gtc0sum)), size=annsize) +
  annotate('text', x=Inf, y=-Inf, hjust=1.02, vjust=-0.5, label=bquote(Sigma ~ ' TM = ' ~ .(fsmmsum)), size=annsize) +
  labs(x = 'Foldseek-MM', y = '') ##'GTcomplex --speed=0')

P5 <- ggplot(data=df, mapping=aes(x=fsmmtm, y=gtc0)) +
  ggtitle('') +
  theme_bw() +
  theme(legend.position = 'none', axis.text=element_text(size=7), axis.title=element_text(size=7)) +
  geom_abline(intercept=0, size=0.1) +
  geom_point(stat='identity', shape=21, size=1.0, color='black', stroke=0.2, fill=colors, alpha=0.5) +
  annotate('text', x=-Inf, y=Inf, hjust=-0.05, vjust=1.8, label=bquote(Sigma ~ ' TM = ' ~ .(gtc0sum)), size=annsize) +
  annotate('text', x=Inf, y=-Inf, hjust=1.02, vjust=-0.5, label=bquote(Sigma ~ ' TM = ' ~ .(fsmmtmsum)), size=annsize) +
  labs(x = 'Foldseek-MM-TM', y = '') ##'GTalign --speed=0')

plot <- grid.arrange(arrangeGrob(P1, P2, P3, P4, P5, ncol=5), nrow=1);

ggsave(filename='${output}.pdf',plot,width=${WIDTH},height=${HEIGHT})
#dev.off();
"
echo "$Rtext" | R --vanilla

