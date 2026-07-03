#!/bin/bash
name=$(basename $0 .sh)
## PARAMS
SORT=besttm
SORT=querytm
SORT=legend
## FILES
WIDTH=3.54; HEIGHT=1.8; [ "$SORT" == "legend" ] && WIDTH=3.54 && HEIGHT=1.2
[ "${SORT:(-3)}" == "own" ] && WIDTH=1.77 && HEIGHT=1.8
GTC0="gtcomplex_pre04_speed0_asm_best.processed.out"
GTC9="gtcomplex_pre04_speed9_asm_best.processed.out"
GTC16="gtcomplex_pre04_speed16_asm_best.processed.out"
USalign="usalign_refn2100_asm_best.processed_gdt.out"
FSMM="foldseek_refn2100_asm_protein_best.processed.out"
FSMMTM="foldseek_refn2100_asm_protein_type1_best.processed.out"
tempfile="__tempfile__"
##
## FUNCTIONS
function ArrangeQueryScores() {
  local infile=$1
  local outfile=$2
  local fieldv1=$3
  local fieldv2=$4
  FLDV1=$fieldv1 FLDV2=$fieldv2 perl -e '
    while(<>){
      @a=split(/\s+/);
      ($a[$ENV{FLDV1}], $a[$ENV{FLDV1}+2]) = ($a[$ENV{FLDV1}+2], $a[$ENV{FLDV1}]) if($a[-1] eq "+") && ($ENV{FLDV1}+2 <= $#a);
      ($a[$ENV{FLDV2}], $a[$ENV{FLDV2}+2]) = ($a[$ENV{FLDV2}+2], $a[$ENV{FLDV2}]) if($a[-1] eq "+") && ($ENV{FLDV2}+2 <= $#a);
      print join(" ",@a),"\n";
    }' $infile >$outfile
}
function GetXYSum() {
  local file=$1
  local cnt=$2
  local fieldv1=$3
  local fieldv2=$4
  local fieldk=$5
  local srt=$6
  NUM=$cnt FLDV1=$fieldv1 FLDV2=$fieldv2 FLDK=$fieldk SRT=$srt perl -e '
    while(<>){
      @a=split(/\s+/); push @sk,$a[$ENV{FLDK}]; 
      push @sv, ($a[$ENV{FLDV1}]<$a[$ENV{FLDV2}])? $a[$ENV{FLDV2}]: $a[$ENV{FLDV1}];
    } 
    if($ENV{SRT} eq "A") {
      @sndx=sort{$sv[$a]<=>$sv[$b]} 0..$#sv; 
    } else {
      @sndx=sort{$sv[$b]<=>$sv[$a]} 0..$#sv; 
    }
    $y=$x="c("; 
    $sum=0; 
    for($i=0;$i<$ENV{NUM} && $i<=$#sndx;$i++){
      $last=($i+1)*0.001 if 0.5<=$sk[$sndx[$i]]; 
      $sum+=$sk[$sndx[$i]]; 
      if($i%10==0 || $ENV{NUM}<=$i+1 || $#sndx<$i+1){
        do{$y.=",";$x.=","} if $i; 
        $y.=sprintf("%.4f",$sum*0.001); 
        $x.=sprintf("%.3f",($i+1)*0.001);
      }
    } 
    $y.=")"; $x.=")"; 
    print $x, " ", $y, " ", $last, " ", $sum*0.001' $file
}
## OUTPUT
output="${name}_${SORT}"
if [[ "$SORT" == "besttm" || "$SORT" == "besttm_own" || "$SORT" == "legend" ]]; then
  NN=14000
  GFld=14; [ "${SORT:(-3)}" == "own" ] && GFld=8
  ## tmscores
  GTC0_dat=("GTcomplex --speed=0" $(GetXYSum "../$GTC0" $NN $GFld $GFld 14 D) 2450.695)
  GTC9_dat=("GTcomplex --speed=9" $(GetXYSum "../$GTC9" $NN $GFld $GFld 14 D) 1360.796)
  GTC16_dat=("GTcomplex --speed=16" $(GetXYSum "../$GTC16" $NN $GFld $GFld 14 D) 153.646)

  FFld=13; [ "$SORT" == "besttm_own" ] && FFld=7
  USalign_dat=("US-align" $(GetXYSum "../$USalign" $NN 7 7 7 D) 294706.219)
  FSMM_dat=("Foldseek-MM" $(GetXYSum "../$FSMM" $NN $FFld $FFld 13 D) 465.685)
  FSMMTM_dat=("Foldseek-MM-TM" $(GetXYSum "../$FSMMTM" $NN $FFld $FFld 13 D) 841.771)


  ## rmsds
  GTC0_r_dat=("GTcomplex --speed=0" $(GetXYSum "../$GTC0" $NN 8 8 16 D))
  GTC9_r_dat=("GTcomplex --speed=9" $(GetXYSum "../$GTC9" $NN 8 8 16 D))
  GTC16_r_dat=("GTcomplex --speed=16" $(GetXYSum "../$GTC16" $NN 8 8 16 D))

  USalign_r_dat=("US-align" $(GetXYSum "../$USalign" $NN 7 7 9 D))
  FSMM_r_dat=("Foldseek-MM" $(GetXYSum "../$FSMM" $NN 7 7 15 D))
  FSMMTM_r_dat=("Foldseek-MM-TM" $(GetXYSum "../$FSMMTM" $NN 7 7 15 D))


elif [[ "$SORT" == "querytm" || "$SORT" == "querytm_own" ]]; then
  ## tmscores
  NN=4000
  GFld=10; [ "${SORT:(-3)}" == "own" ] && GFld=4
  ArrangeQueryScores "../$GTC0" "$tempfile" 4 10; GTC0_dat=("GTcomplex --speed=0" $(GetXYSum "$tempfile" $NN $GFld $GFld 10 D) 2450.695)
  ArrangeQueryScores "../$GTC9" "$tempfile" 4 10; GTC9_dat=("GTcomplex --speed=9" $(GetXYSum "$tempfile" $NN $GFld $GFld 10 D) 1360.796)
  ArrangeQueryScores "../$GTC16" "$tempfile" 4 10; GTC16_dat=("GTcomplex --speed=16" $(GetXYSum "$tempfile" $NN $GFld $GFld 10 D) 153.646)

  FFld=9; [ "$SORT" == "querytm_own" ] && FFld=3
  ArrangeQueryScores "../$USalign" "$tempfile" 3 11; USalign_dat=("US-align" $(GetXYSum "$tempfile" $NN 3 3 3 D) 294706.219)
  ArrangeQueryScores "../$FSMM" "$tempfile" 3 9; FSMM_dat=("Foldseek-MM" $(GetXYSum "$tempfile" $NN $FFld $FFld 9 D) 465.685)
  ArrangeQueryScores "../$FSMMTM" "$tempfile" 3 9; FSMMTM_dat=("Foldseek-MM-TM" $(GetXYSum "$tempfile" $NN $FFld $FFld 9 D) 841.771)


  ## rmsds
  ArrangeQueryScores "../$GTC0" "$tempfile" 4 10; GTC0_r_dat=("GTcomplex --speed=0" $(GetXYSum "$tempfile" $NN 4 4 16 D))
  ArrangeQueryScores "../$GTC9" "$tempfile" 4 10; GTC9_r_dat=("GTcomplex --speed=9" $(GetXYSum "$tempfile" $NN 4 4 16 D))
  ArrangeQueryScores "../$GTC16" "$tempfile" 4 10; GTC16_r_dat=("GTcomplex --speed=16" $(GetXYSum "$tempfile" $NN 4 4 16 D))

  ArrangeQueryScores "../$USalign" "$tempfile" 3 11; USalign_r_dat=("US-align" $(GetXYSum "$tempfile" $NN 3 3 9 D))
  ArrangeQueryScores "../$FSMM" "$tempfile" 3 9; FSMM_r_dat=("Foldseek-MM" $(GetXYSum "$tempfile" $NN 3 3 15 D))
  ArrangeQueryScores "../$FSMMTM" "$tempfile" 3 9; FSMMTM_r_dat=("Foldseek-MM-TM" $(GetXYSum "$tempfile" $NN 3 3 15 D))


fi

Rtext="
library(ggplot2);
library(scales);
library(gridExtra);
##pdf('${output}.pdf',family='sans',width=3,height=3,pointsize=1);

dat <- list(
  '${GTC0_r_dat[0]}'=cbind(x=${GTC0_r_dat[1]},y=${GTC0_r_dat[2]}), 
  '${GTC9_r_dat[0]}'=cbind(x=${GTC9_r_dat[1]},y=${GTC9_r_dat[2]}), 
  '${GTC16_r_dat[0]}'=cbind(x=${GTC16_r_dat[1]},y=${GTC16_r_dat[2]}), 
  '${USalign_r_dat[0]}'=cbind(x=${USalign_r_dat[1]},y=${USalign_r_dat[2]}), 
  '${FSMM_r_dat[0]}'=cbind(x=${FSMM_r_dat[1]},y=${FSMM_r_dat[2]}), 
  '${FSMMTM_r_dat[0]}'=cbind(x=${FSMMTM_r_dat[1]},y=${FSMMTM_r_dat[2]}));

##credit: Roman Lustrik, stackoverflow
list.names <- names(dat)
lns <- sapply(dat, nrow)
dat <- as.data.frame(do.call('rbind', dat))
dat\$group <- rep(list.names, lns)
dat\$group <- factor(dat\$group, levels = rev(unique(dat\$group)))


OWN=('${SORT:(-3)}' == 'own');

mypalette <- c(
  '#191A19', '#006000', '#639763', ##'#56b160', 
  '#a43131', ##'#ff3535',
  '#BC6FF1', '#892CDC')##, '#52057B')

myltypes <- c(
  'solid', '224282F2', '2262', ##'73',
  'solid', ##'F1',
  '224282F2', 'F1')##, 'solid')

p10wlegend <- ggplot(dat, aes(x = x, y = y, colour = group, linetype = group)) +
  theme_bw() +
  theme(legend.text = element_text(size = 7), legend.key.width = unit(0.04,'npc'), legend.key.height = unit(0.02,'npc'), legend.position = 'bottom') +
  geom_line(aes(linetype = group), linewidth = 0.3) +
  scale_linetype_manual(name = '', breaks = list.names, values = myltypes) +
  scale_colour_manual(name = '', breaks = list.names, values = mypalette) + guides(colour = guide_legend(nrow = 3), linetype = guide_legend(nrow = 3))

p12wlegend <- ggplot(dat, aes(x = x, y = y)) +
  theme_bw() +
  theme(legend.text = element_text(size = 7), legend.key.width = unit(0.04,'npc'), legend.key.height = unit(0.02,'npc'), legend.position = 'bottom') +
  geom_point(aes(shape = group), size = 1.5, stroke = 0.3) +
  scale_shape_manual(name = '', breaks = list.names, values = c(seq(0,length(list.names)-4),seq(length(list.names),length(list.names)+3))) +
  ##scale_shape_manual(name = '', breaks = list.names, values = seq(0,length(list.names))) +
  scale_colour_manual(name = '', breaks = list.names, values = mypalette) + guides(colour = guide_legend(nrow = 1))

P4 <- ggplot(dat, aes(x = x, y = y, colour = group, linetype = group)) +
  ggtitle('') +
  theme_bw() +
  theme(legend.position = 'none', plot.title = element_text(size = 7), axis.title = element_text(size = 7), axis.text = element_text(size = 7)) +
  labs(x=expression(paste('# top hits ('%*%10^{3},')')), y=expression(paste('Cumulative RMSD ('%*%10^{3},')'))) +
  annotate('text', x=-Inf, y=Inf, hjust=-0.05, vjust=1.8, label='Ref-BA-2-100', size=3) +
  geom_line(linewidth = 0.2) +
  scale_linetype_manual(breaks = list.names, values = myltypes) +
  scale_colour_manual(breaks = list.names, values = mypalette)


dat <- list(
  '${GTC0_dat[0]}'=cbind(x=${GTC0_dat[1]},y=${GTC0_dat[2]}), 
  '${GTC9_dat[0]}'=cbind(x=${GTC9_dat[1]},y=${GTC9_dat[2]}), 
  '${GTC16_dat[0]}'=cbind(x=${GTC16_dat[1]},y=${GTC16_dat[2]}), 
  '${USalign_dat[0]}'=cbind(x=${USalign_dat[1]},y=${USalign_dat[2]}), 
  '${FSMM_dat[0]}'=cbind(x=${FSMM_dat[1]},y=${FSMM_dat[2]}), 
  '${FSMMTM_dat[0]}'=cbind(x=${FSMMTM_dat[1]},y=${FSMMTM_dat[2]}));

list.names <- names(dat)
lns <- sapply(dat, nrow)
dat <- as.data.frame(do.call('rbind', dat))
dat\$group <- rep(list.names, lns)
dat\$group <- factor(dat\$group, levels = rev(unique(dat\$group)))

ylimGT0 <- max(${GTC0_dat[2]}) * 1.02;

vlines <- c(
  ${GTC0_dat[3]},
  ${GTC9_dat[3]},
  ${GTC16_dat[3]},
  ${USalign_dat[3]},
  ${FSMM_dat[3]},
  ${FSMMTM_dat[3]});

P1 <- ggplot(dat, aes(x = x, y = y, colour = group, linetype = group)) +
  ggtitle('') +
  theme_bw() +
  theme(legend.position = 'none', plot.title = element_text(size = 7), axis.title = element_text(size = 7), axis.text = element_text(size = 7)) +
  labs(x=expression(paste('# top hits ('%*%10^{3},')')), y=expression(paste('Cumulative TM-score ('%*%10^{3},')'))) +
  {if(OWN)annotate('text', x=-Inf, y=Inf, hjust=-0.05, vjust=1.8, label='Ref-BA-2-100', size=3)} +
  geom_line(linewidth = 0.2) +
  scale_linetype_manual(breaks = list.names, values = myltypes) +
  scale_colour_manual(breaks = list.names, values = mypalette) +
  {if(!OWN)geom_vline(xintercept = vlines, linetype = myltypes, color = mypalette, linewidth = 0.2)}


# extract legend from ggplot (credit: Joachim Schork)
extract_legend <- function(my_ggp) {
  step1 <- ggplot_gtable(ggplot_build(my_ggp))
  step2 <- which(sapply(step1\$grobs, function(x) x\$name) == 'guide-box')
  step3 <- step1\$grobs[[step2]]
  return(step3)
}

legend10 <- extract_legend(p10wlegend);
legend12 <- extract_legend(p12wlegend);

if('${SORT}'=='legend') {
  plot <- grid.arrange(arrangeGrob(legend10, nrow=2), nrow=1);
} else if(OWN) {
  plot <- P1;
} else {
  plot <- grid.arrange(arrangeGrob(P1, P4, ncol=2), nrow=1);
}

ggsave(filename='${output}.pdf',plot,width=${WIDTH},height=${HEIGHT})
#dev.off();
"
echo "$Rtext" | R --vanilla

