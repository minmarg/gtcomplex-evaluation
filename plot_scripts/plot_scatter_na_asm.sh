#!/bin/bash
name=$(basename $0 .sh)
## PARAMS
WIDTH=7.08; HEIGHT=1.8
output="${name}"
export GTC0="gtcomplex_pre015_speed0_na_asm.processed.out"
export GTC4="gtcomplex_pre015_speed4_na_asm.processed.out"
export GTC9="gtcomplex_pre015_speed9_na_asm.processed.out"
export GTC10="gtcomplex_pre015_speed10_na_asm.processed.out"
export USalign="usalign_refn2100_na_asm.processed.out"
export USalignFast="usalign_fast_refn2100_na_asm.processed.out"
TMPDATFILE=calscat.dat
perl -e '
open(F,"../$ENV{GTC0}") or die "ERROR: $ENV{GTC0}";
while(<F>){@a = split(/\s+/); $H{"$a[0]__$a[1]"}{GTC0} = $a[14];} close(F);
open(F,"../$ENV{GTC4}") or die "ERROR: $ENV{GTC4}";
while(<F>){@a = split(/\s+/); $H{"$a[0]__$a[1]"}{GTC4} = $a[14];} close(F);
open(F,"../$ENV{GTC9}") or die "ERROR: $ENV{GTC9}";
while(<F>){@a = split(/\s+/); $H{"$a[0]__$a[1]"}{GTC9} = $a[14];} close(F);
open(F,"../$ENV{GTC10}") or die "ERROR: $ENV{GTC10}";
while(<F>){@a = split(/\s+/); $H{"$a[0]__$a[1]"}{GTC10} = $a[14];} close(F);
open(F,"../$ENV{USalign}") or die "ERROR: $ENV{USalign}";
while(<F>){@a = split(/\s+/); $H{"$a[0]__$a[1]"}{USAL} = $a[7];} close(F);
open(F,"../$ENV{USalignFast}") or die "ERROR: $ENV{USalignFast}";
while(<F>){@a = split(/\s+/); $H{"$a[0]__$a[1]"}{USALF} = $a[7];} close(F);
foreach $k(keys %H) {
  next unless exists $H{$k}{GTC0};
  next unless exists $H{$k}{GTC4};
  next unless exists $H{$k}{GTC9};
  next unless exists $H{$k}{GTC10};
  next unless exists $H{$k}{USAL};
  next unless exists $H{$k}{USALF};
  printf("%-16s %10s %10s %10s %10s %10s %10s\n",$k,$H{$k}{GTC0},$H{$k}{GTC4},$H{$k}{GTC9},$H{$k}{GTC10},$H{$k}{USAL},$H{$k}{USALF});
}' >${TMPDATFILE}
Rtext="
library(ggplot2);
library(scales);
library(gridExtra);
##pdf('${output}.pdf',family='sans',width=3,height=3,pointsize=1);
Dlst <- scan('${TMPDATFILE}',comment.char='#',what=list(name=character(),gtc0=double(),gtc4=double(),gtc9=double(),gtc10=double(),usal=double(),usalf=double()));
N <- length(Dlst\$name); N
colors <- rep('steelblue', N);

gtc0sum <- sprintf('%.2f',sum(Dlst\$gtc0));
gtc4sum <- sprintf('%.2f',sum(Dlst\$gtc4));
gtc9sum <- sprintf('%.2f',sum(Dlst\$gtc9));
gtc10sum <- sprintf('%.2f',sum(Dlst\$gtc10));
usalsum <- sprintf('%.2f',sum(Dlst\$usal));
usalfsum <- sprintf('%.2f',sum(Dlst\$usalf));

annsize <- 2.0;

df <- data.frame(gtc0=Dlst\$gtc0,gtc4=Dlst\$gtc4,gtc9=Dlst\$gtc9,gtc10=Dlst\$gtc10,usal=Dlst\$usal,usalf=Dlst\$usalf,name=Dlst\$name,cols=colors);

P1 <- ggplot(data=df, mapping=aes(x=gtc4, y=gtc0)) +
  ggtitle('') +
  theme_bw() +
  theme(legend.position = 'none', axis.text=element_text(size=7), axis.title=element_text(size=7)) +
  geom_abline(intercept=0, size=0.1) +
  geom_point(stat='identity', shape=21, size=1.0, color='black', stroke=0.2, fill=colors, alpha=0.5) +
  annotate('text', x=-Inf, y=Inf, hjust=-0.05, vjust=1.8, label=bquote(Sigma ~ ' TM = ' ~ .(gtc0sum)), size=annsize) +
  annotate('text', x=Inf, y=-Inf, hjust=1.02, vjust=-0.5, label=bquote(Sigma ~ ' TM = ' ~ .(gtc4sum)), size=annsize) +
##  scale_x_continuous(limits = c(0.2, 1.0)) +
  labs(x = 'GTcomplex --speed=4', y = 'GTcomplex --speed=0')

P2 <- ggplot(data=df, mapping=aes(x=gtc9, y=gtc0)) +
  ggtitle('') +
  theme_bw() +
  theme(legend.position = 'none', axis.text=element_text(size=7), axis.title=element_text(size=7)) +
  geom_abline(intercept=0, size=0.1) +
  geom_point(stat='identity', shape=21, size=1.0, color='black', stroke=0.2, fill=colors, alpha=0.5) +
  annotate('text', x=-Inf, y=Inf, hjust=-0.05, vjust=1.8, label=bquote(Sigma ~ ' TM = ' ~ .(gtc0sum)), size=annsize) +
  annotate('text', x=Inf, y=-Inf, hjust=1.02, vjust=-0.5, label=bquote(Sigma ~ ' TM = ' ~ .(gtc9sum)), size=annsize) +
##  scale_x_continuous(limits = c(0.2, 1.0)) +
  labs(x = 'GTcomplex --speed=9', y = '') ##'GTcomplex --speed=0')

P3 <- ggplot(data=df, mapping=aes(x=gtc10, y=gtc0)) +
  ggtitle('') +
  theme_bw() +
  theme(legend.position = 'none', axis.text=element_text(size=7), axis.title=element_text(size=7)) +
  geom_abline(intercept=0, size=0.1) +
  geom_point(stat='identity', shape=21, size=1.0, color='black', stroke=0.2, fill=colors, alpha=0.5) +
  annotate('text', x=-Inf, y=Inf, hjust=-0.05, vjust=1.8, label=bquote(Sigma ~ ' TM = ' ~ .(gtc0sum)), size=annsize) +
  annotate('text', x=Inf, y=-Inf, hjust=1.02, vjust=-0.5, label=bquote(Sigma ~ ' TM = ' ~ .(gtc10sum)), size=annsize) +
##  scale_x_continuous(limits = c(0.2, 1.0)) +
  labs(x = 'GTcomplex --speed=10', y = '') ##'GTcomplex --speed=0')

P4 <- ggplot(data=df, mapping=aes(x=usal, y=gtc0)) +
  ggtitle('') +
  theme_bw() +
  theme(legend.position = 'none', axis.text=element_text(size=7), axis.title=element_text(size=7)) +
  geom_abline(intercept=0, size=0.1) +
  geom_point(stat='identity', shape=21, size=1.0, color='black', stroke=0.2, fill=colors, alpha=0.5) +
  annotate('text', x=-Inf, y=Inf, hjust=-0.05, vjust=1.8, label=bquote(Sigma ~ ' TM = ' ~ .(gtc0sum)), size=annsize) +
  annotate('text', x=Inf, y=-Inf, hjust=1.02, vjust=-0.5, label=bquote(Sigma ~ ' TM = ' ~ .(usalsum)), size=annsize) +
##  scale_x_continuous(limits = c(0.2, 1.0)) +
  labs(x = 'US-align', y = '') ##'GTcomplex --speed=0')

P5 <- ggplot(data=df, mapping=aes(x=usalf, y=gtc0)) +
  ggtitle('') +
  theme_bw() +
  theme(legend.position = 'none', axis.text=element_text(size=7), axis.title=element_text(size=7)) +
  geom_abline(intercept=0, size=0.1) +
  geom_point(stat='identity', shape=21, size=1.0, color='black', stroke=0.2, fill=colors, alpha=0.5) +
  annotate('text', x=-Inf, y=Inf, hjust=-0.05, vjust=1.8, label=bquote(Sigma ~ ' TM = ' ~ .(gtc0sum)), size=annsize) +
  annotate('text', x=Inf, y=-Inf, hjust=1.02, vjust=-0.5, label=bquote(Sigma ~ ' TM = ' ~ .(usalfsum)), size=annsize) +
##  scale_x_continuous(limits = c(0.2, 1.0)) +
  labs(x = 'US-align -fast', y = '') ##'GTcomplex --speed=0')

plot <- grid.arrange(arrangeGrob(P1, P2, P3, P4, P5, ncol=5), nrow=1);

ggsave(filename='${output}.pdf',plot,width=${WIDTH},height=${HEIGHT})
#dev.off();
"
echo "$Rtext" | R --vanilla

