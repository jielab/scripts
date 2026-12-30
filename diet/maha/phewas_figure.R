# Plot and count the two primary scores on the common family of tested phecodes.
maha_phewas_figure <- function(results) {
    d <- results %>% filter(Diet %in% c("MAHA","DASH"), is.finite(p_raw)) %>%
        group_by(phenotype) %>% filter(n_distinct(Diet) == 2) %>% ungroup()
    if (!nrow(d) || anyDuplicated(d[c("Diet","phenotype")])) stop("Expected one test per score and phecode")
    codes <- d %>% distinct(phenotype, category) %>% arrange(category, suppressWarnings(as.numeric(phenotype)), phenotype) %>%
        mutate(x = row_number())
    if (anyDuplicated(codes$phenotype)) stop("Inconsistent disease category across scores")
    threshold <- .05/nrow(codes)
    d <- d %>% inner_join(codes, by=c("phenotype","category")) %>%
        mutate(logP = -log10(pmax(p_raw,.Machine$double.xmin)), significant = p_raw < threshold) %>%
        group_by(Diet) %>% mutate(display = if (max(logP)>10) if_else(logP <= 10, logP, 10+40*(logP-10)/(max(logP)-10)) else logP) %>% ungroup()
    groups <- codes %>% group_by(category) %>% summarise(mid=mean(x), .groups="drop")
    pal <- setNames(scales::hue_pal()(nrow(groups)),groups$category)
    theme0 <- theme_classic(base_size=10) + theme(plot.title=element_text(face="bold"),legend.position="none")
    dots <- function(score,title) {
        z <- filter(d,Diet==score)
        ggplot(z,aes(x,display,color=category)) +
            geom_hline(yintercept=-log10(threshold),linetype=2,linewidth=.35,color="grey40") +
            geom_point(size=.8,alpha=.8) +
            ggrepel::geom_text_repel(data=slice_max(z,logP,n=8,with_ties=FALSE),
              aes(label=description),size=2.4,color="grey15",seed=7,max.overlaps=Inf,box.padding=.2) +
            scale_color_manual(values=pal) + scale_x_continuous(limits=c(.5,nrow(codes)+.5),expand=c(0,0)) +
            labs(title=title,x=NULL,y=expression(-log[10](italic(P))~"(compressed above 10)")) +
            theme0 + theme(axis.text.x=element_blank(),axis.ticks.x=element_blank())
    }
    counts <- d %>% group_by(category,Diet) %>% summarise(hits=sum(significant),.groups="drop") %>%
        left_join(groups,by="category")
    width <- min(quantile(diff(sort(groups$mid)),.10)*.32,12)
    counts <- counts %>% mutate(pos=mid+if_else(Diet=="DASH",-width*.55,width*.55))
    stripes <- counts %>% filter(Diet=="DASH",hits>1) %>% rowwise() %>%
        mutate(y=list(seq(1,hits-.1,by=2))) %>% unnest(y) %>% ungroup()
    bars <- ggplot(counts,aes(pos,hits,fill=category)) + geom_col(width=width) +
        geom_segment(data=stripes,aes(x=pos-width/2+.15,xend=pos+width/2-.15,y=y,yend=y),
           inherit.aes=FALSE,linewidth=.28,color="white") +
        scale_fill_manual(values=pal) +
        scale_x_continuous(breaks=groups$mid,labels=groups$category,limits=c(.5,nrow(codes)+.5),expand=c(0,0)) +
        labs(title="c   Bonferroni-significant associations",subtitle="DASH, striped     MAHA, solid",
             x=NULL,y="Phecodes") + theme0 +
        theme(axis.text.x=element_text(angle=56,hjust=1,size=8),plot.subtitle=element_text(size=8))
    plot <- patchwork::wrap_plots(dots("MAHA","a   MAHA"),dots("DASH","b   DASH"),bars,ncol=1,heights=c(1,1,.85))
    list(plot=plot,tests=d,category_counts=counts,threshold=threshold)
}
