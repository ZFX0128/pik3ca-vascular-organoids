# Recovered stromal composition analysis. Plot dimensions, labels and palette follow the original.
args <- commandArgs(TRUE)
if (!length(args) %in% 2:3) stop("Usage: stromal_composition.R annotated_stromal.rds out_dir [font]")
suppressPackageStartupMessages(library(SeuratObject))
library(ggplot2)
library(cowplot)
cols <- c("Fibroblast-like 1"="#5F866A", "Fibroblast-like 2"="#8CAA8A",
          "ECM-rich fibroblasts"="#B3C4A6", "Myofibroblast-like"="#BD7643",
          "Perivascular-like"="#2E9588", "IFN-high inflammatory"="#9C1F24")
md <- readRDS(args[1])[[]]
if (!"stromal_fig5" %in% names(md) && "state" %in% names(md)) md$stromal_fig5 <- md$state
if (!"sample" %in% names(md) && "sample_id" %in% names(md)) md$sample <- md$sample_id
if (!all(c("stromal_fig5", "sample") %in% names(md))) stop("Missing stromal state or sample labels.")
samples <- c("WT1","WT2","PIK1","PIK2")
stopifnot(!anyNA(md$stromal_fig5), !anyNA(md$sample),
          setequal(as.character(md$stromal_fig5),names(cols)),
          setequal(as.character(md$sample),samples))
counts <- table(sample=factor(md$sample,samples), state=factor(md$stromal_fig5,names(cols)))
dat <- as.data.frame(100 * prop.table(counts,1), responseName="percent")
p <- ggplot(dat, aes(sample, percent, fill=state)) +
  geom_col(width=.78) +
  scale_fill_manual(values=cols, breaks=names(cols)) +
  scale_y_continuous(breaks=seq(0,100,25), expand=expansion(mult=0)) +
  coord_cartesian(ylim=c(0,100)) +
  labs(x=NULL,y="Stromal composition (%)",fill=NULL) +
  theme_classic(base_size=5.6, base_family=if (length(args) == 3L) args[3] else "Arial") +
  theme(text=element_text(face="plain",colour="black"),
        axis.text=element_text(size=5.6,colour="black"),
        axis.title.y=element_text(size=6),
        axis.line=element_line(linewidth=.23),
        axis.ticks=element_line(linewidth=.23),
        axis.ticks.length=grid::unit(.6,"mm"),
        legend.text=element_text(size=5.6),
        legend.key.height=grid::unit(3.6,"mm"),
        legend.key.width=grid::unit(3.6,"mm"))
out <- args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
write.table(dat, file.path(out, "stromal_composition.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
body <- p + theme(legend.position="none")
key <- get_legend(p + theme(legend.position="right"))
for (fmt in c("pdf","png")) {
  dev <- if (fmt=="pdf") grDevices::cairo_pdf else "png"
  ggsave(file.path(out,paste0("stromal_composition_40x60mm.",fmt)),
         body,device=dev,width=40,height=60,units="mm",dpi=600,bg="white")
  ggsave(file.path(out,paste0("stromal_legend.",fmt)),
         key,device=dev,width=32,height=28,units="mm",dpi=600,bg="white")
}
