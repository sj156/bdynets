from pathlib import Path
root=Path(r"D:\research\work\BDCN\divvy simulation")
text=(root/"scripts/postprocess_gls_chi5_comparison.R").read_text(encoding="utf-8")
text=text.replace('results/gls_lags_1_3_12_chi5_20261211','results/gls_lags_1_3_12_chi5_discount050_099_20261211')
text=text.replace('arm <- Sys.getenv("GLS_CHI_ARM");stopifnot(arm %in% c("A_chi1","B_chi5"))\nout <- file.path(base,arm)',
    'arm <- "discount_050_099"\nout <- base')
text=text.replace('N <- length(s$tau);saved <-', '''stopifnot(all(s$discount %in% cfg$discount_grid))
occupancy <- as.data.frame(table(factor(s$discount,levels=cfg$discount_grid)))
names(occupancy) <- c("discount","count")
occupancy$discount <- as.numeric(as.character(occupancy$discount))
occupancy$probability <- occupancy$count/sum(occupancy$count)
write.csv(occupancy,file.path(out,"discount_occupancy.csv"),row.names=FALSE)
N <- length(s$tau);saved <-''')
text=text.replace('chi_update_steps=cfg$chi_update_steps,sampling_seconds=fit$elapsed,',
    'chi_update_steps=cfg$chi_update_steps,discount_grid=cfg$discount_grid,discount_prior=cfg$discount_prior,sampling_seconds=fit$elapsed,')
(root/"scripts/postprocess_gls_discount050_099.R").write_text(text,encoding="utf-8")
print("Prepared wide-grid posterior diagnostics and occupancy output.")
