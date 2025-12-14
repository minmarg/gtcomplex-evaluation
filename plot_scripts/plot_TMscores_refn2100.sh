#!/bin/bash
name=$(basename $0 .sh)
## PARAMS
SORT=besttm
SORT=querytm
##SORT=legend
## FILES
WIDTH=7.08; HEIGHT=1.8; [ "$SORT" == "legend" ] && HEIGHT=0.8
[ "${SORT:(-3)}" == "own" ] && WIDTH=1.77 && HEIGHT=1.8
GTC0="gtcomplex_prescore04_speed0.processed.out"
GTC4="gtcomplex_prescore04_speed4.processed.out"
GTC9="gtcomplex_prescore04_speed9.processed.out"
GTC10="gtcomplex_prescore04_speed10.processed.out"
GTC12="gtcomplex_prescore04_speed12.processed.out"
GTC16="gtcomplex_prescore04_speed16.processed.out"
USalign="usalign-refn2100.processed_gdt.out"
USalignFast="usalign-fast-refn2100.processed_gdt.out"
FSMM="foldseek_refn2100_protein.processed.out"
FSMMTM="foldseek_refn2100_protein_type1.processed.out"
##
GTC0g="gtcomplex_prescore04_speed0.processed_gdt.out"
GTC4g="gtcomplex_prescore04_speed4.processed_gdt.out"
GTC9g="gtcomplex_prescore04_speed9.processed_gdt.out"
GTC10g="gtcomplex_prescore04_speed10.processed_gdt.out"
GTC12g="gtcomplex_prescore04_speed12.processed_gdt.out"
GTC16g="gtcomplex_prescore04_speed16.processed_gdt.out"
USalign="usalign-refn2100.processed_gdt.out"
USalignFast="usalign-fast-refn2100.processed_gdt.out"
FSMMg="foldseek_refn2100_protein.processed_gdt.out"
FSMMTMg="foldseek_refn2100_protein_type1.processed_gdt.out"
## FUNCTIONS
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
  NN=8000
  GFld=14; [ "${SORT:(-3)}" == "own" ] && GFld=8
  ## tmscores
  GTC0_dat=("GTcomplex --speed=0" $(GetXYSum "../$GTC0" $NN $GFld $GFld 14 D) 3801.381)
  GTC4_dat=("GTcomplex --speed=4" $(GetXYSum "../$GTC4" $NN $GFld $GFld 14 D) 3456.546)
  GTC9_dat=("GTcomplex --speed=9" $(GetXYSum "../$GTC9" $NN $GFld $GFld 14 D) 2149.159)
  GTC10_dat=("GTcomplex --speed=10" $(GetXYSum "../$GTC10" $NN $GFld $GFld 14 D) 1376.657)
  GTC12_dat=("GTcomplex --speed=12" $(GetXYSum "../$GTC12" $NN $GFld $GFld 14 D) 615.386)
  GTC16_dat=("GTcomplex --speed=16" $(GetXYSum "../$GTC16" $NN $GFld $GFld 14 D) 194.954)

  FFld=13; [ "$SORT" == "besttm_own" ] && FFld=7
  USalign_dat=("US-align" $(GetXYSum "../$USalign" $NN 7 7 7 D) 252154.989)
  USalign_fast_dat=("US-align -fast" $(GetXYSum "../$USalignFast" $NN 7 7 7 D) 225055.930)
  FSMM_dat=("Foldseek-MM" $(GetXYSum "../$FSMM" $NN $FFld $FFld 13 D) 195.783)
  FSMMTM_dat=("Foldseek-MM-TM" $(GetXYSum "../$FSMMTM" $NN $FFld $FFld 13 D) 661.614)


  ## rmsds
  GTC0_r_dat=("GTcomplex --speed=0" $(GetXYSum "../$GTC0" $NN 8 8 16 D))
  GTC4_r_dat=("GTcomplex --speed=4" $(GetXYSum "../$GTC4" $NN 8 8 16 D))
  GTC9_r_dat=("GTcomplex --speed=9" $(GetXYSum "../$GTC9" $NN 8 8 16 D))
  GTC10_r_dat=("GTcomplex --speed=10" $(GetXYSum "../$GTC10" $NN 8 8 16 D))
  GTC12_r_dat=("GTcomplex --speed=12" $(GetXYSum "../$GTC12" $NN 8 8 16 D))
  GTC16_r_dat=("GTcomplex --speed=16" $(GetXYSum "../$GTC16" $NN 8 8 16 D))

  USalign_r_dat=("US-align" $(GetXYSum "../$USalign" $NN 7 7 9 D))
  USalign_fast_r_dat=("US-align -fast" $(GetXYSum "../$USalignFast" $NN 7 7 9 D))
  FSMM_r_dat=("Foldseek-MM" $(GetXYSum "../$FSMM" $NN 7 7 15 D))
  FSMMTM_r_dat=("Foldseek-MM-TM" $(GetXYSum "../$FSMMTM" $NN 7 7 15 D))

  ## gdtts
  GTC0_g_dat=("GTcomplex --speed=0" $(GetXYSum "../$GTC0g" $NN 8 8 14 D))
  GTC4_g_dat=("GTcomplex --speed=4" $(GetXYSum "../$GTC4g" $NN 8 8 14 D))
  GTC9_g_dat=("GTcomplex --speed=9" $(GetXYSum "../$GTC9g" $NN 8 8 14 D))
  GTC10_g_dat=("GTcomplex --speed=10" $(GetXYSum "../$GTC10g" $NN 8 8 14 D))
  GTC12_g_dat=("GTcomplex --speed=12" $(GetXYSum "../$GTC12g" $NN 8 8 14 D))
  GTC16_g_dat=("GTcomplex --speed=16" $(GetXYSum "../$GTC16g" $NN 8 8 14 D))

  USalign_g_dat=("US-align" $(GetXYSum "../$USalign" $NN 7 7 15 D))
  USalign_fast_g_dat=("US-align -fast" $(GetXYSum "../$USalignFast" $NN 7 7 15 D))
  FSMM_g_dat=("Foldseek-MM" $(GetXYSum "../$FSMMg" $NN 7 7 13 D))
  FSMMTM_g_dat=("Foldseek-MM-TM" $(GetXYSum "../$FSMMTMg" $NN 7 7 13 D))


elif [[ "$SORT" == "querytm" || "$SORT" == "querytm_own" ]]; then
  ## tmscores
  NN=1000
  GFld=10; [ "${SORT:(-3)}" == "own" ] && GFld=4
  GTC0_dat=("GTcomplex --speed=0" $(GetXYSum "../$GTC0" $NN $GFld $GFld 10 D) 3801.381)
  GTC4_dat=("GTcomplex --speed=4" $(GetXYSum "../$GTC4" $NN $GFld $GFld 10 D) 3456.546)
  GTC9_dat=("GTcomplex --speed=9" $(GetXYSum "../$GTC9" $NN $GFld $GFld 10 D) 2149.159)
  GTC10_dat=("GTcomplex --speed=10" $(GetXYSum "../$GTC10" $NN $GFld $GFld 10 D) 1376.657)
  GTC12_dat=("GTcomplex --speed=12" $(GetXYSum "../$GTC12" $NN $GFld $GFld 10 D) 615.386)
  GTC16_dat=("GTcomplex --speed=16" $(GetXYSum "../$GTC16" $NN $GFld $GFld 10 D) 194.954)

  FFld=9; [ "$SORT" == "besttm_own" ] && FFld=3
  USalign_dat=("US-align" $(GetXYSum "../$USalign" $NN 3 3 3 D) 252154.989)
  USalign_fast_dat=("US-align -fast" $(GetXYSum "../$USalignFast" $NN 3 3 3 D) 225055.930)
  FSMM_dat=("Foldseek-MM" $(GetXYSum "../$FSMM" $NN $FFld $FFld 9 D) 195.783)
  FSMMTM_dat=("Foldseek-MM-TM" $(GetXYSum "../$FSMMTM" $NN $FFld $FFld 9 D) 661.614)


  ## rmsds
  GTC0_r_dat=("GTcomplex --speed=0" $(GetXYSum "../$GTC0" $NN 4 4 16 D))
  GTC4_r_dat=("GTcomplex --speed=4" $(GetXYSum "../$GTC4" $NN 4 4 16 D))
  GTC9_r_dat=("GTcomplex --speed=9" $(GetXYSum "../$GTC9" $NN 4 4 16 D))
  GTC10_r_dat=("GTcomplex --speed=10" $(GetXYSum "../$GTC10" $NN 4 4 16 D))
  GTC12_r_dat=("GTcomplex --speed=12" $(GetXYSum "../$GTC12" $NN 4 4 16 D))
  GTC16_r_dat=("GTcomplex --speed=16" $(GetXYSum "../$GTC16" $NN 4 4 16 D))

  USalign_r_dat=("US-align" $(GetXYSum "../$USalign" $NN 3 3 9 D))
  USalign_fast_r_dat=("US-align -fast" $(GetXYSum "../$USalignFast" $NN 3 3 9 D))
  FSMM_r_dat=("Foldseek-MM" $(GetXYSum "../$FSMM" $NN 3 3 15 D))
  FSMMTM_r_dat=("Foldseek-MM-TM" $(GetXYSum "../$FSMMTM" $NN 3 3 15 D))

  ## gdtts
  GTC0_g_dat=("GTcomplex --speed=0" $(GetXYSum "../$GTC0g" $NN 4 4 10 D))
  GTC4_g_dat=("GTcomplex --speed=4" $(GetXYSum "../$GTC4g" $NN 4 4 10 D))
  GTC9_g_dat=("GTcomplex --speed=9" $(GetXYSum "../$GTC9g" $NN 4 4 10 D))
  GTC10_g_dat=("GTcomplex --speed=10" $(GetXYSum "../$GTC10g" $NN 4 4 10 D))
  GTC12_g_dat=("GTcomplex --speed=12" $(GetXYSum "../$GTC12g" $NN 4 4 10 D))
  GTC16_g_dat=("GTcomplex --speed=16" $(GetXYSum "../$GTC16g" $NN 4 4 10 D))

  USalign_g_dat=("US-align" $(GetXYSum "../$USalign" $NN 3 3 11 D))
  USalign_fast_g_dat=("US-align -fast" $(GetXYSum "../$USalignFast" $NN 3 3 11 D))
  FSMM_g_dat=("Foldseek-MM" $(GetXYSum "../$FSMMg" $NN 3 3 9 D))
  FSMMTM_g_dat=("Foldseek-MM-TM" $(GetXYSum "../$FSMMTMg" $NN 3 3 9 D))


fi

Rtext="
library(ggplot2);
library(scales);
library(gridExtra);
##pdf('${output}.pdf',family='sans',width=3,height=3,pointsize=1);

dat <- list(
  '${GTC0_r_dat[0]}'=cbind(x=${GTC0_r_dat[1]},y=${GTC0_r_dat[2]}), 
  '${GTC4_r_dat[0]}'=cbind(x=${GTC4_r_dat[1]},y=${GTC4_r_dat[2]}), 
  '${GTC9_r_dat[0]}'=cbind(x=${GTC9_r_dat[1]},y=${GTC9_r_dat[2]}), 
  '${GTC10_r_dat[0]}'=cbind(x=${GTC10_r_dat[1]},y=${GTC10_r_dat[2]}), 
  '${GTC12_r_dat[0]}'=cbind(x=${GTC12_r_dat[1]},y=${GTC12_r_dat[2]}), 
  '${GTC16_r_dat[0]}'=cbind(x=${GTC16_r_dat[1]},y=${GTC16_r_dat[2]}), 
  '${USalign_r_dat[0]}'=cbind(x=${USalign_r_dat[1]},y=${USalign_r_dat[2]}), 
  '${USalign_fast_r_dat[0]}'=cbind(x=${USalign_fast_r_dat[1]},y=${USalign_fast_r_dat[2]}), 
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

P4 <- ggplot(dat, aes(x = x, y = y, colour = group, linetype = group)) +
  ggtitle('') +
  theme_bw() +
  theme(legend.position = 'none', plot.title = element_text(size = 7), axis.title = element_text(size = 7), axis.text = element_text(size = 7)) +
  labs(x=expression(paste('# top hits ('%*%10^{3},')')), y=expression(paste('Cumulative RMSD ('%*%10^{3},')'))) +
  annotate('text', x=-Inf, y=Inf, hjust=-0.05, vjust=1.8, label='Ref-2-100', size=3) +
  geom_line(linewidth = 0.2) +
  scale_linetype_manual(breaks = list.names, values = myltypes) +
  scale_colour_manual(breaks = list.names, values = mypalette)


dat <- list(
  '${GTC0_g_dat[0]}'=cbind(x=${GTC0_g_dat[1]},y=${GTC0_g_dat[2]}), 
  '${GTC4_g_dat[0]}'=cbind(x=${GTC4_g_dat[1]},y=${GTC4_g_dat[2]}), 
  '${GTC9_g_dat[0]}'=cbind(x=${GTC9_g_dat[1]},y=${GTC9_g_dat[2]}), 
  '${GTC10_g_dat[0]}'=cbind(x=${GTC10_g_dat[1]},y=${GTC10_g_dat[2]}), 
  '${GTC12_g_dat[0]}'=cbind(x=${GTC12_g_dat[1]},y=${GTC12_g_dat[2]}), 
  '${GTC16_g_dat[0]}'=cbind(x=${GTC16_g_dat[1]},y=${GTC16_g_dat[2]}), 
  '${USalign_g_dat[0]}'=cbind(x=${USalign_g_dat[1]},y=${USalign_g_dat[2]}), 
  '${USalign_fast_g_dat[0]}'=cbind(x=${USalign_fast_g_dat[1]},y=${USalign_fast_g_dat[2]}), 
  '${FSMM_g_dat[0]}'=cbind(x=${FSMM_g_dat[1]},y=${FSMM_g_dat[2]}), 
  '${FSMMTM_g_dat[0]}'=cbind(x=${FSMMTM_g_dat[1]},y=${FSMMTM_g_dat[2]}));

list.names <- names(dat)
lns <- sapply(dat, nrow)
dat <- as.data.frame(do.call('rbind', dat))
dat\$group <- rep(list.names, lns)
dat\$group <- factor(dat\$group, levels = rev(unique(dat\$group)))

P3 <- ggplot(dat, aes(x = x, y = y, colour = group, linetype = group)) +
  ggtitle('') +
  theme_bw() +
  theme(legend.position = 'none', plot.title = element_text(size = 7), axis.title = element_text(size = 7), axis.text = element_text(size = 7)) +
  labs(x=expression(paste('# top hits ('%*%10^{3},')')), y=expression(paste('Cumulative GDT_TS ('%*%10^{3},')'))) +
  geom_line(linewidth = 0.2) +
  scale_linetype_manual(breaks = list.names, values = myltypes) +
  scale_colour_manual(breaks = list.names, values = mypalette)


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

ylimGT0 <- max(${GTC0_dat[2]}) * 1.02;

vlines <- c(
  ${GTC0_dat[3]},
  ${GTC4_dat[3]},
  ${GTC9_dat[3]},
  ${GTC10_dat[3]},
  ${GTC12_dat[3]},
  ${GTC16_dat[3]},
  ${USalign_dat[3]},
  ${USalign_fast_dat[3]},
  ${FSMM_dat[3]},
  ${FSMMTM_dat[3]});

P1 <- ggplot(dat, aes(x = x, y = y, colour = group, linetype = group)) +
  ggtitle('') +
  theme_bw() +
  theme(legend.position = 'none', plot.title = element_text(size = 7), axis.title = element_text(size = 7), axis.text = element_text(size = 7)) +
  labs(x=expression(paste('# top hits ('%*%10^{3},')')), y=expression(paste('Cumulative TM-score ('%*%10^{3},')'))) +
  {if(OWN)annotate('text', x=-Inf, y=Inf, hjust=-0.05, vjust=1.8, label='Ref-2-100', size=3)} +
  geom_line(linewidth = 0.2) +
  scale_linetype_manual(breaks = list.names, values = myltypes) +
  scale_colour_manual(breaks = list.names, values = mypalette) +
  {if(!OWN)geom_vline(xintercept = vlines, linetype = myltypes, color = mypalette, linewidth = 0.2)}


dat <- list(
  '${GTC0_dat[0]}'=cbind(x=${GTC0_dat[5]},y=${GTC0_dat[4]}), 
  '${GTC4_dat[0]}'=cbind(x=${GTC4_dat[5]},y=${GTC4_dat[4]}), 
  '${GTC9_dat[0]}'=cbind(x=${GTC9_dat[5]},y=${GTC9_dat[4]}), 
  '${GTC10_dat[0]}'=cbind(x=${GTC10_dat[5]},y=${GTC10_dat[4]}), 
  '${GTC12_dat[0]}'=cbind(x=${GTC12_dat[5]},y=${GTC12_dat[4]}), 
  '${GTC16_dat[0]}'=cbind(x=${GTC16_dat[5]},y=${GTC16_dat[4]}), 
  '${USalign_dat[0]}'=cbind(x=${USalign_dat[5]},y=${USalign_dat[4]}), 
  '${USalign_fast_dat[0]}'=cbind(x=${USalign_fast_dat[5]},y=${USalign_fast_dat[4]}), 
  '${FSMM_dat[0]}'=cbind(x=${FSMM_dat[5]},y=${FSMM_dat[4]}), 
  '${FSMMTM_dat[0]}'=cbind(x=${FSMMTM_dat[5]},y=${FSMMTM_dat[4]}));

list.names <- names(dat)
dat <- as.data.frame(do.call('rbind', dat))
dat\$group <- rep(list.names, 1)
dat\$group <- factor(dat\$group, levels = rev(unique(dat\$group)))

P2 <- ggplot(dat, aes(x = x, y = y, colour = group)) +
  ggtitle('') +
  theme_bw() +
  theme(legend.position = 'none', panel.grid.minor = element_blank(), plot.title = element_text(size = 7), axis.title = element_text(size = 7), axis.text = element_text(size = 7)) +
  labs(x=expression(paste('Runtime (sec)')), y='') + ##expression(paste('Cumulative TM-score ('%*%10^{3},')'))) +
  ylim(0,NA) +
  geom_point(aes(shape = group), size = 1.3, stroke = 0.2) +
  annotation_logticks(sides = 'b', short = unit(0.003,'npc'), mid = unit(0.006,'npc'), long = unit(0.008,'npc')) +
  scale_shape_manual(breaks = list.names, values = c(seq(0,length(list.names)-4),seq(length(list.names),length(list.names)+3))) +
  scale_colour_manual(breaks = list.names, values = mypalette) +
  scale_x_continuous(trans = log10_trans(),
    breaks = function(x) {
      bs <- extended_breaks(Q=c(1,5))(log10(x));
      10^(bs[bs %% 1 == 0])
    },
##    breaks = trans_breaks('log10', function(x) 10^x),
    labels = trans_format('log10', math_format(10^.x)))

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
  plot <- grid.arrange(arrangeGrob(legend10, legend12, nrow=2), nrow=1);
} else if(OWN) {
  plot <- P1;
} else {
  plot <- grid.arrange(arrangeGrob(P1, P2, P3, P4, ncol=4), nrow=1);
}

ggsave(filename='${output}.pdf',plot,width=${WIDTH},height=${HEIGHT})
#dev.off();
"
echo "$Rtext" | R --vanilla

