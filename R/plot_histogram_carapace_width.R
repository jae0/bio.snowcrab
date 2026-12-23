
plot_histogram_carapace_width = function( 
    M, 
    years=as.character(2012:2022), 
    mau="region",
    plot_sex="male",
    yvar="den",
    xspan=NULL,
    Mdelta = 3,  # skip every Mdelta
    pcex = 1.0,
    cols = c("gray40", "gray90" ),
    width=1792, 
    height=2048,
    ftype = "png",
    plotoutdir = NULL ) {
    

    if (0) {
        yvar="den"
        xspan=NULL
        plot_sex=sx 
        Mdelta=xd   # x-label intervals
        pcex = 1.0
        cols = sxcol
        width=1792
        height=2048
        ftype = "png"
        plotoutdir = file.path(outdir, names(yr_groups)[yg]) 
    }
     

    maus = management_areal_units( mau=mau )  
 

    # xspan = span(plot_sex)

    sex_code = switch( plot_sex,
        male = "0",
        female = "1"
    )

    xlabs = discretize_data(span=xspan) # midpoints

    if (!is.null(plotoutdir)) {
        dir.create( plotoutdir, recursive=TRUE, showWarnings=FALSE )

        fn = file.path( plotoutdir, paste( plot_sex, yvar, ftype, sep=".") )

        if (grepl("\\.pdf$", fn)) {
            message("warning: PDF options needs to be tweaked ")
            pdf(file=fn, width=6, height=8, bg='white')
        }  else if (grepl("\\.png$", fn)) {
            png(filename=fn, width=width, height=height, pointsize=12, res=192, bg='white')  
        } else{
            message("Format not implemented... ", ftype)
        }

    } else {
        dev.new()
    }    

    nrows = length(years)
    ncols = maus[["n"]]

    if (!exists("auid", M)) {
        if (ncols==1) {
            M[["auid"]] = maus[["internal"]]
        } else {
            message( "auid not found in data")
        }
    }

    pl = layout( matrix( c(1:(ncols*nrows)), nrow=nrows, ncol=ncols, byrow=F ) )
    # par(oma=c(5, 4, 4, 1)) # outer margins default:  c(0, 1, 0, 1)'c(bottom, left, top, right)'
    par(oma=c(6, 6, 6, 1)) # outer margins default:  c(0, 1, 0, 1)'c(bottom, left, top, right)'
    par(mar=c(0.2, 0.4, 0.4, 1.2))
 
    M$Y = M[[yvar]]

    yranges = M[year %in% years, .(ymax=sum(Y, na.rm=TRUE)), by=.(auid, year, sex, cwd)]
    yran = yranges[, .(yx=max(ymax, na.rm=TRUE)), by=.(auid,sex) ]

    # Restrict to the plotted sex before constructing x-axis bins
    M$cw = as.numeric( as.character(M$cwd) )
    M = M[ sex == sex_code & cw < xspan[2] & cw > xspan[1], ]

    # xaxis values derived from the actual plotted bins for this sex
    rn = sort( unique( M$cw ) )
    expected_rn = discretize_data( span=xspan )
    bins_match = all( vapply(
        rn,
        function(v) any( abs(v - expected_rn) <= 1e-3 ),
        logical(1)
    ) )
    if (!bins_match) {
        warning(
            "Cached size_distributions bins for ", plot_sex,
            " do not match xspan = c(", paste(xspan, collapse=", "),
            "). Regenerate with size_distributions(..., toget='crude', redo=TRUE)."
        )
    }

    M$cwd = factor( M$cw, levels=rn )

    # for printing labels (indexed against actual bin vector rn)
    rj = seq(Mdelta, length(rn), by=Mdelta)
    xlabs = rn[rj]

      

    for (a in 1:maus[["n"]]) {
    
    ylim=c(0, yran[ auid==maus[["internal"]][a] & sex==sex_code, yx ])
 
    for (b in 1:length(years)) {
        ms = M[ 
            auid == maus[["internal"]][a] &
            year == years[b] &
            sex == sex_code & 
            mat %in% c("0", "1"), 
            which = TRUE]  # return only row numbers
        
        skip_plot = FALSE
        if (length(ms)==0) {
            toplot = data.table(cwd=rn, "0"=0, "1"=0)
            skip_plot =TRUE
        } else {
            toplot = dcast( M[ms,],
                formula= cwd ~ mat, 
                value.var="Y",
                fun.aggregate=mean, na.rm=TRUE   # should not be needing this.. in case a larger subset is chosen
            )
            toplot$cwd = as.numeric(as.character( toplot$cwd  ))
            toplot = toplot[ data.table(cwd=rn), on="cwd"]
            for (col_nm in c("0", "1")) {
                if (!col_nm %in% names(toplot)) toplot[[col_nm]] = 0
                toplot[ is.na(get(col_nm)), (col_nm) := 0 ]
            }
        }

        if ( a==3 && years[b] %in% as.character(c(1998:2000)) ) {
            skip_plot = TRUE
        }

        axes = TRUE
        if (skip_plot)  axes=FALSE

        axisnames = FALSE
        if ( b == nrows ) axisnames = TRUE  # last row

        mids = as.numeric( barplot( t( toplot[, c("1", "0")] ),
            space=0L, axisnames=axisnames, ylim=ylim, axes=axes, col=cols,
            xpd=FALSE, lwd=0.001, las=1,
            xaxt="n", cex.axis=pcex, cex.names=pcex, axis.lty=1
        ) )

        if ( b == nrows && length(rj) > 0 ) {
            # align last row labels with actual bar centers
            axis(1, at=mids[rj], labels=round(xlabs, 0) )
        }

        if ( b == 1 ) {
            mtext(maus[["labels"]][a], side=3, line=0, cex=pcex  )
        }

        if ( a == ncols) {
            text( max(mids)*0.9, ylim[2]*2/3, years[b], cex=pcex )
        }

        if (!skip_plot) {
            ref_cw = switch( plot_sex, female = 55, male = 95 )
            if (!is.null(ref_cw) && ref_cw >= min(rn) && ref_cw <= max(rn)) {
                l = approx( x=rn, y=mids, xout=ref_cw )$y
                abline( v=l, lwd=1.5, lty="dotted", col="gray40" )
            }
            axis(2, las=2, cex=pcex*0.75)
        }  

    }}
 
    mtext("Carapace width (mm) / Largeur de la carapace (mm) ", side=1, outer=TRUE, line=2.5, cex=pcex)
    mtext(expression(paste("No. / ", km^2)), side=2, outer=TRUE, line=3, cex=pcex)
    
    # print(fn)

    if (!is.null(plotoutdir)) {
        print(fn)
        dev.off()  
    }

}


