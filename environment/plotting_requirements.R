# Optional installation helper. Never installs fonts or reruns analysis.
pkgs<-c('ggplot2','cowplot','patchwork','ggrepel','scales','ragg','svglite','systemfonts','ggtext','digest')
missing<-pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing))install.packages(missing,repos='https://cloud.r-project.org')
cat('Installed versions (may differ from the frozen historical versions):\n')
print(sapply(pkgs,function(p)as.character(packageVersion(p))))
cat('Arial must be available from a lawful local installation. See historical version records for original environments.\n')
