# New, independent re-digitization of the 3 saved reference figures, December 2026.
# Run from Trial_KM/. Zero-based pixel coordinates, origin at upper left.
# The original points are read ONLY after extraction to report discrepancies.
out1 <- file.path("results","digitized")
dir.create(out1, recursive=TRUE, showWarnings=FALSE)
spec <- list(
 checkmate=list(file="checkmate 5 years.png", w=1091,h=453,
    x0=134.5,x1=1044,m=78,y1=46,y0=295,
    arms=c("Nivolumab","Docetaxel"), end=c(75,69), ref="checkmate5y_nivo_vs_doce.csv"),
 flaura=list(file="flaura_5years.jpg",w=2640,h=1743,
    x0=574.5,x1=2549,m=54,y1=87.5,y0=1327.5,
    arms=c("Osimertinib","Comparator_EGFR_TKI"),end=c(52,52),ref="flaura5y_osi_vs_comparator.csv"),
 keynote=list(file="Keynote 5 years.png",w=1710,h=877,
    x0=275,x1=1510,m=78,y1=124,y0=612,
    arms=c("Pembrolizumab","Chemotherapy"),end=c(75.5,74.3),ref="keynote_pembro_vs_chemo.xlsx"))
# Exclude colored text, annotations and keys using pixel rectangles.
mask_arm <- function(im,k,j) {
 r <- im[,,1]; g <- im[,,2]; b <- im[,,3]
 if (k=="checkmate") {
   mask <- if(j==1) b-r>0.16 & b-g>0.07 else r-b>0.16 & r-g>0.16
   mask[1:170,264:320] <- FALSE
   mask[1:221,404:470] <- FALSE
   mask[1:247,549:603] <- FALSE
   mask[1:255,686:748] <- FALSE
   mask[1:255,822:893] <- FALSE
   mask[1:253,952:ncol(mask)] <- FALSE
   if(j==2) mask[,946:ncol(mask)] <- FALSE
   # Curves overlap at the start. Use visible trace in the shared region.
   mask[,135:198] <- (abs(b-r) > 0.12)[,135:198]
 } else if(k=="flaura") {
   mask <- if(j==1) b-r>0.23 & b-g>0.14 else r-b>0.25 & r-g>0.24
 } else {
   mask <- if(j==1) g-r>0.15 & b-r>0.12 else r-g>0.13 & b-g>0.085
   mask[1:281,444:ncol(mask)] <- FALSE
   mask[282:303,474:548] <- FALSE
   mask[1:386,660:ncol(mask)] <- FALSE
   mask[1:449,851:ncol(mask)] <- FALSE
   mask[1:469,1040:ncol(mask)] <- FALSE
   mask[1:498,1231:ncol(mask)] <- FALSE
 }
 mask
}
trace_arm <- function(im,k,j,a) {
 mask <- mask_arm(im,k,j)
 step <- (a$x1-a$x0)/a$m
 x <- seq(ceiling(a$x0),round(a$x0+a$end[j]*step))
 y <- vapply(x,function(i) {
    v <- which(mask[,i+1])-1L
    v <- v[v>=a$y1-4 & v<=a$y0]
    if(length(v)) median(v) else NA_real_
 },numeric(1))
 # Center short censor ticks, interpolate occlusions, then enforce KM monotonicity.
 valid <- is.finite(y)
 stopifnot(mean(valid)>.7)
 y <- approx(x[valid], y[valid], xout=x,rule=2)$y
 y <- runmed(y,5,endrule="median")
 y <- pmax(a$y1,pmin(a$y0,isoreg(x,y)$yf))
 tm <- seq(0,a$end[j],by=0.1)
 s <- approx(c(0,(x[x>a$x0]-a$x0)/step),c(1,(a$y0-y[x>a$x0])/(a$y0-a$y1)),xout=tm,rule=2)$y
 stopifnot(all(diff(s)<=1e-9),all(s>=0 & s<=1))
 data.frame(time=round(tm,1),surv=round(s,4),arm=a$arms[j])
}
extract <- function(k) {
 a <- spec[[k]]
 path <- file.path("source_images",a$file)
 im <- if(grepl("jpg$",path)) jpeg::readJPEG(path) else png::readPNG(path)
 stopifnot(dim(im)[1]==a$h,dim(im)[2]==a$w)
 pts <- do.call(rbind,lapply(1:2,function(j)trace_arm(im,k,j,a)))
 write.csv(pts,file.path(out1,paste0(k,".csv")),row.names=FALSE)
 # Diagnostic overlay in native image coordinates.
 png(file.path(out1,paste0(k,"_overlay.png")),width=a$w,height=a$h)
 par(mar=rep(0,4),xaxs="i",yaxs="i")
 plot.new();plot.window(xlim=c(-0.5,a$w-.5),ylim=c(a$h-.5,-.5))
 rasterImage(as.raster(im),-.5,a$h-.5,a$w-.5,-.5,interpolate=FALSE)
 for (arm in a$arms) {
   v <- pts[pts$arm==arm,]
   lines(a$x0+v$time*(a$x1-a$x0)/a$m,a$y0-v$surv*(a$y0-a$y1),col="#00FF30",lwd=1.4)
 }
 dev.off()
 refpath <- file.path("original_points",a$ref)
 old <- if(grepl("xlsx$",refpath)) as.data.frame(readxl::read_excel(refpath)) else read.csv(refpath)
 old$time <- round(old$time,1)
 z <- merge(pts,old,by=c("arm","time"),suffixes=c("_new","_original"))
 stopifnot(nrow(z)==nrow(pts),nrow(z)==nrow(old))
 do.call(rbind,lapply(a$arms,function(arm){
   d <- z[z$arm==arm,];err <- abs(d$surv_new-d$surv_original)*100
   data.frame(trial=k,arm=arm,n=nrow(d),mean_abs_pp=round(mean(err),3),
              max_abs_pp=round(max(err),3),worst_month=d$time[which.max(err)])
 }))
}
qc <- do.call(rbind,lapply(names(spec),extract))
write.csv(qc,file.path(out1,"comparison.csv"),row.names=FALSE)
print(qc)

