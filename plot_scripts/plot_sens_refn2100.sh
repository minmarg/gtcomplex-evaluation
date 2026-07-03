#!/bin/bash
name=$(basename $0 .sh)
## PARAMS
NQRS=55
DNAME="Ref-2-100"
LEGEND=0 ##legend only
WIDTH=2.36; HEIGHT=1.8
[ "${LEGEND}" == "1" ] && WIDTH=7.08 && HEIGHT=0.8
## FILES
GTC0="gtcomplex_prescore04_speed0.sens_tm.out"
GTC4="gtcomplex_prescore04_speed4.sens_tm.out"
GTC9="gtcomplex_prescore04_speed9.sens_tm.out"
GTC10="gtcomplex_prescore04_speed10.sens_tm.out"
GTC12="gtcomplex_prescore04_speed12.sens_tm.out"
GTC16="gtcomplex_prescore04_speed16.sens_tm.out"
USalign="usalign-refn2100.sens_tm.out"
USalignFast="usalign-fast-refn2100.sens_tm.out"
FSMM="foldseek_refn2100_protein.sens_tm.out"
FSMMTM="foldseek_refn2100_protein_type1.sens_tm.out"
## FUNCTIONS
function GetXYRec() {
  local file=$1
  NQRS=$NQRS perl -e '
    while(<>){ @a=split(/\s+/); push @sv, $a[1]; } 
    @sndx=sort{$sv[$b]<=>$sv[$a]} 0..$#sv; 
    $y=$x="c("; $A=0; $N=$ENV{NQRS};
    for($i=$c=0;$i<=$#sndx;$i++){
      do{$y.=",";$x.=","} if $c;
      $A+=$sv[$sndx[$i]];
      $y.=sprintf("%.4f",$sv[$sndx[$i]]); 
      $x.=sprintf("%.4f",(++$c)/$N);
    } 
    for(;$i<$N;$i++){
      do{$y.=",";$x.=","} if $c;
      $y.=sprintf("%.4f",0); 
      $x.=sprintf("%.4f",(++$c)/$N);
    } 
    $y.=")"; $x.=")"; $At=sprintf("%.3f",$A/$N); 
    print $x, " ", $y, " ", $At' $file
}
## OUTPUT
output="${name}"
[ "${LEGEND}" == "1" ] && output="${name}_legend"

GTC0_dat=("GTcomplex --speed=0" $(GetXYRec "$GTC0"))
GTC4_dat=("GTcomplex --speed=4" $(GetXYRec "$GTC4"))
GTC9_dat=("GTcomplex --speed=9" $(GetXYRec "$GTC9"))
GTC10_dat=("GTcomplex --speed=10" $(GetXYRec "$GTC10"))
GTC12_dat=("GTcomplex --speed=12" $(GetXYRec "$GTC12"))
GTC16_dat=("GTcomplex --speed=16" $(GetXYRec "$GTC16"))

USalign_dat=("US-align" $(GetXYRec "$USalign"))
USalign_fast_dat=("US-align -fast" $(GetXYRec "$USalignFast"))
FSMM_dat=("Foldseek-MM" $(GetXYRec "$FSMM"))
FSMMTM_dat=("Foldseek-MM-TM" $(GetXYRec "$FSMMTM"))



Rtext="
library(ggplot2);
library(scales);
library(gridExtra);

dat <- list(
  '${GTC0_dat[0]}'=cbind(x=${GTC0_dat[1]},y=${GTC0_dat[2]}), 
  '${GTC4_dat[0]}'=cbind(x=${GTC4_dat[1]},y=${GTC4_dat[2]}), 
  '${GTC9_dat[0]}'=cbind(x=${GTC9_dat[1]},y=${GTC9_dat[2]}), 
  '${GTC10_dat[0]}'=cbind(x=${GTC10_dat[1]},y=${GTC10_dat[2]}), 
  '${GTC12_dat[0]}'=cbind(x=${GTC12_dat[1]},y=${GTC12_dat[2]}), 
  '${GTC16_dat[0]}'=cbind(x=${GTC16_dat[1]},y=${GTC16_dat[2]}), 
  '${USalign_dat[0]}'=cbind(x=${USalign_dat[1]},y=${USalign_dat[2]}), 
  '${USalign_fast_dat[0]}'=cbind(x=${USalign_fast_dat[1]},y=${USalign_fast_dat[2]}), 
  '${FSMM_dat[0]}'=cbind(x=${FSMM_dat[1]},y=${FSMM_dat[2]}), 
  '${FSMMTM_dat[0]}'=cbind(x=${FSMMTM_dat[1]},y=${FSMMTM_dat[2]}));

list.names <- names(dat)
lns <- sapply(dat, nrow)
dat <- as.data.frame(do.call('rbind', dat))
dat\$group <- rep(list.names, lns)
dat\$group <- factor(dat\$group, levels = rev(unique(dat\$group)))

mypalette <- c(
  '#191A19', '#0f3113', '#006000', '#008800', '#466f46', '#639763', ##'#56b160', 
  '#a43131', '#ff3535',
  '#BC6FF1', '#892CDC')##, '#52057B')

myltypes <- c(
  'solid', 'F1', '224282F2', 'F4448444', 'F282', '2262', ##'73',
  'solid', 'F1',
  '224282F2', 'F1')##, 'solid')

p10wlegend <- ggplot(dat, aes(x = x, y = y, colour = group)) +
  theme_bw() +
  theme(legend.text = element_text(size = 7), legend.key.width = unit(0.04,'npc'), legend.key.height = unit(0.02,'npc'), legend.position = 'bottom') +
  geom_line(aes(linetype = group), linewidth = 0.3) +
  scale_linetype_manual(name = '', breaks = list.names, values = myltypes) +
  scale_colour_manual(name = '', breaks = list.names, values = mypalette) + guides(colour = guide_legend(nrow = 1))

p12wlegend <- ggplot(dat, aes(x = x, y = y)) +
  theme_bw() +
  theme(legend.text = element_text(size = 7), legend.key.width = unit(0.04,'npc'), legend.key.height = unit(0.02,'npc'), legend.position = 'bottom') +
  geom_point(aes(shape = group), size = 1.5, stroke = 0.3) +
  scale_shape_manual(name = '', breaks = list.names, values = c(seq(0,length(list.names)-4),seq(length(list.names),length(list.names)+3))) +
  ##scale_shape_manual(name = '', breaks = list.names, values = seq(0,length(list.names))) +
  scale_colour_manual(name = '', breaks = list.names, values = mypalette) + guides(colour = guide_legend(nrow = 1))

auc <- list(
  '${GTC0_dat[0]}'=cbind(x=0.02,y=0.75-0.08*0,a=${GTC0_dat[3]}), 
  '${GTC4_dat[0]}'=cbind(x=0.02,y=0.75-0.08*1,a=${GTC4_dat[3]}), 
  '${GTC9_dat[0]}'=cbind(x=0.02,y=0.75-0.08*2,a=${GTC9_dat[3]}), 
  '${GTC10_dat[0]}'=cbind(x=0.02,y=0.75-0.08*3,a=${GTC10_dat[3]}), 
  '${GTC12_dat[0]}'=cbind(x=0.02,y=0.75-0.08*4,a=${GTC12_dat[3]}), 
  '${GTC16_dat[0]}'=cbind(x=0.02,y=0.75-0.08*5,a=${GTC16_dat[3]}), 
  '${USalign_dat[0]}'=cbind(x=0.02,y=0.75-0.08*6,a=${USalign_dat[3]}), 
  '${USalign_fast_dat[0]}'=cbind(x=0.02,y=0.75-0.08*7,a=${USalign_fast_dat[3]}), 
  '${FSMM_dat[0]}'=cbind(x=0.02,y=0.75-0.08*8,a=${FSMM_dat[3]}), 
  '${FSMMTM_dat[0]}'=cbind(x=0.02,y=0.75-0.08*9,a=${FSMMTM_dat[3]}));

list.names <- names(auc)
auc <- as.data.frame(do.call('rbind', auc))
auc\$group <- rep(list.names, 1)
auc\$group <- factor(auc\$group, levels = rev(unique(auc\$group)))

PP <- ggplot(dat, aes(x = x, y = y, colour = group, linetype = group)) +
  theme_bw() +
  theme(legend.position = 'none', plot.title = element_text(size = 7), axis.title = element_text(size = 7), axis.text = element_text(size = 7)) +
  labs(x='Fraction of queries', y='Top-5 sensitivity') +
  annotate('text', x=1, y=Inf, hjust=1, vjust=1.8, label='$DNAME', size=3) +
  annotate('text', x=0.02, y=0.8, hjust=0.1, vjust=-0.2, label='AUC:', size=2.4) +
  geom_line(linewidth = 0.3) +
  scale_linetype_manual(breaks = list.names, values = myltypes) +
  scale_colour_manual(breaks = list.names, values = mypalette) + 
  scale_shape_manual(breaks = list.names, values = c(seq(0,length(list.names)-4),seq(length(list.names),length(list.names)+3))) +
  geom_point(data = auc, aes(x = x, y = y, shape = group), size = 1.3, stroke = 0.2) +
  geom_text(data = auc, aes(x = x, y = y, label = format(signif(as.numeric(a), 3), trim=TRUE)), hjust=-0.4, size=2.4)


# extract legend from ggplot (credit: Joachim Schork)
extract_legend <- function(my_ggp) {
  step1 <- ggplot_gtable(ggplot_build(my_ggp))
  step2 <- which(sapply(step1\$grobs, function(x) x\$name) == 'guide-box')
  step3 <- step1\$grobs[[step2]]
  return(step3)
}

legend10 <- extract_legend(p10wlegend);
legend12 <- extract_legend(p12wlegend);

if('${LEGEND}'=='1') {
  plot <- grid.arrange(arrangeGrob(legend10, legend12, nrow=2), nrow=1);
} else {
  plot <- PP;
}

ggsave(filename='${output}.pdf',plot,width=${WIDTH},height=${HEIGHT})
#dev.off();
"
echo "$Rtext" | R --vanilla

