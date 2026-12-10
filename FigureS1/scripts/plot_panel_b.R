args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
library(ggplot2)
library(svglite)
library(ragg)

d <- read.csv(args[1], check.names=FALSE)
stopifnot(nrow(d)==35, !anyDuplicated(d$replicon), all(d$scenario=='candidate73_outside_iMGE'))
d <- d[order(-d$n_isolates, seq_len(nrow(d))), ]
d$column <- factor(rep(c('First 18','Remaining 17'),c(18,17)),levels=c('First 18','Remaining 17'))
d$replicon <- factor(d$replicon,levels=rev(d$replicon))
d$highlight <- ifelse(d$rank_with_tie_break<=5,'Top five by degree','Other markers')

p <- ggplot(d,aes(n_isolates,replicon,fill=highlight)) +
  geom_col(width=.72) +
  geom_text(aes(label=n_isolates), hjust=-.23, size=4.65, color='#29333e') +
  facet_wrap(~column, nrow=1, scales='free_y') +
  scale_fill_manual(values=c('Top five by degree'='#275D90','Other markers'='#A9B6C1'),
                    breaks=c('Top five by degree','Other markers')) +
  scale_x_continuous(limits=c(0,107), breaks=c(0,25,50,75,100), expand=expansion(mult=0)) +
  labs(x='Isolates with a replicon marker (n)', y=NULL, fill=NULL) +
  theme_classic(base_size=14,base_family='Helvetica') +
  theme(strip.text=element_blank(), strip.background=element_blank(),
        axis.text.y=element_text(size=14,colour='#26313b', margin=margin(r=6)),
        axis.text.x=element_text(size=13,colour='#26313b'), axis.ticks.y=element_blank(),
        axis.title.x=element_text(size=14,margin=margin(t=8)),
        legend.position='bottom', legend.text=element_text(size=13),
        legend.margin=margin(t=3), legend.key.width=grid::unit(8,'mm'),
        panel.spacing=grid::unit(9,'mm'), panel.grid.major.x=element_line(color='#e9edf0',linewidth=.3),
        plot.margin=margin(3,14,5,2))
stopifnot(nrow(ggplot_build(p)$data[[1]])==35)
ggsave(paste0(args[2],'.pdf'),p,width=14,height=6.2,device=pdf)
ggsave(paste0(args[2],'.svg'),p,width=14,height=6.2,device=svglite)
ggsave(paste0(args[2],'.png'),p,width=14,height=6.2,dpi=180,device=agg_png)
