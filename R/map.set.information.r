

map.set.information = function(p, outdir, variables, mapyears, 
  interpolate.method='tps', theta=p$pres*25, ptheta=theta/2.3,
  idp=2, log.variable=TRUE, predlocs=NULL, positive_only=TRUE,
  minN=10, probs=c(0.025, 0.975) ) {

  set = snowcrab.db( p=p, DS="set.biologicals")

  vnsall = bio.snowcrab::snowcrab.variablelist("all.data")
  vnsall = intersect( vnsall, names(set) )

  ratio_vars = c("sexratio.all", "sexratio.mat", "sexratio.imm")
  nolog.variables = c("t", "z", "julian", vnsall[grep("cw", vnsall)])
  log.variables = vnsall[ !vnsall %in% nolog.variables ]

  mass_vars = log.variables[ grep('mass', log.variables)]
  no_vars = log.variables[ grep('no', log.variables)]

  if (missing(variables)) variables = vnsall

    # define compact list of variable year combinations for parallel processing
    if (missing(mapyears)) mapyears = sort( unique(set$yr) )
    if (exists( "libs", p)) RLibrary( p$libs )

    nplon = length( seq(min(p$corners$plon), max(p$corners$plon), by = p$pres) )
    nplat = length( seq(min(p$corners$plat), max(p$corners$plat), by = p$pres) )

    if (is.null(predlocs)) {
      o = get_predlocs(p)
      predlocs = o[["predlocs"]]
      aoi = o[["aoi"]]
      o = NULL
    }

    # Precompute loop-invariant objects and default settings
    theta_default = theta
    ptheta_default = ptheta
    log_default = log.variable
    probs_default = probs

    predlocs_aoi = as.matrix( predlocs[ aoi, .(plon, plat) ] )
    cols = colorRampPalette(
      c("darkblue", "cyan", "green", "yellow", "orange", "darkred", "black"),
      space = "Lab"
    )

    # Preload and reproject static map layers once (matches aegis_map defaults)
    map_pp = spatial_parameters( spatial_domain="SSE" )
    map_proj = map_pp$aegis_proj4string_planar_km
    map_crs = st_crs( map_proj )

    isobs = isobath_db(
      spatial_domain=map_pp$spatial_domain,
      depths=c(100, 200, 300, 400, 500)
    )
    st_crs(isobs) = st_crs( projection_proj4string("lonlat_wgs84") )
    isobs_sp = as( st_transform(isobs, crs=map_crs), "Spatial" )

    coast_sp = as(
      aegis.coastline::coastline_db(
        p=p, DS="eastcoast_gadm", project_to=map_crs
      ),
      "Spatial"
    )

    lines_raw = aegis.polygons::area_lines.db( DS="cfa.regions" )
    lines_planar = lapply( lines_raw, function(ln) {
      lonlat2planar( ln, proj.type=map_proj )
    } )

    for ( v in variables ) {

      # Reset per-variable parameters to caller defaults
      theta_v = theta_default
      ptheta_v = ptheta_default
      log_v = log_default
      probs_v = probs_default
      ratio = FALSE

      if (grepl('ratio', v)) {
        theta_v = 40
        ptheta_v = theta_v / 2.3
        ratio = TRUE
        log_v = FALSE
      }

      if (v %in% no_vars) {
        probs_v = c(0, 0.975)
      }

      if (v %in% nolog.variables) {
        theta_v = 35
        ptheta_v = theta_v / 2.3
        log_v = FALSE
      }

      sv = set[[v]]
      sv0 = sv[ which( sv>0 ) ]

      # offset for log transformation
      offset = quantile( sv0, probs=0, na.rm=TRUE )

      # range of all years
      er = quantile( sv0, probs=probs_v, na.rm=TRUE )

      for ( y in mapyears ) {

          outfn = paste( v,y, sep=".")
          outloc = file.path( outdir,v)

          vns = c("plon","plat",v)
          set_xyz = set[ yr==y, ..vns ]
          setnames( set_xyz, v, "z" )
          set_xyz = set_xyz[ , .( z=mean(z, na.rm=TRUE) ), by=.(plon,plat) ]
          set_xyz = set_xyz[is.finite(z),]

          if(nrow(set_xyz)<minN)next() #skip to next variable if not enough data

          if (ratio) {
            er=c(0,1)
            withdata = which(is.finite( set_xyz$z ))
          } else {
            if (positive_only) withdata = which(set_xyz$z > 0)
          }

          ler = er

          if (length(withdata) < 3) {
            print(paste("skipped",v, y, "<3 data points to create map", sep="."))
            next()
          }

          # Sparse radius search avoids allocating a dense n_aoi x n_obs matrix
          dn = fields.rdist.near(
            predlocs_aoi,
            as.matrix( set_xyz[ withdata, .(plon, plat) ] ),
            delta=ptheta_v,
            mean.neighbor=20
          )
          near_idx = which( dn$ra >= 0 & dn$ra < ptheta_v )
          if (length(near_idx) == 0L) {
            print(paste("skipped", v, y, "no prediction points within ptheta", sep="."))
            next()
          }
          shortrange = if (is.matrix(dn$ind)) {
            sort( unique( dn$ind[ near_idx, 1L ] ) )
          } else {
            dn$ind[1L]
          }
          ips = aoi[ shortrange ]

          if (log_v){
            set_xyz$z = log10(set_xyz$z+offset)
            ler=log10(er+offset)
          }

          datarange = seq( ler[1], ler[2], length.out=50)
          set_xyz = na.omit(set_xyz)

          if (nrow(set_xyz) < minN || is.na(er[1])) next() #skip to next variable if not enough data


          if(interpolate.method=='mba'){
            # seems suspect ..
            u= MBA::mba.surf(x=set_xyz[,.(plon,plat,z)], nplon, nplat, sp=TRUE, extend=TRUE   )
            pred_xyz = cbind( predlocs[ips, 1:2], u$xyz.est@data$z[ips] )
          }

          if(interpolate.method=='tps'){

            u= fastTps(x=set_xyz[,.(plon,plat)] , Y=set_xyz[["z"]], theta=theta_v )
            xyz = cbind( predlocs[ips, 1:2], predict(u, xnew=predlocs[ips,1:2]))
          }

          if(interpolate.method=='idw'){
            # broken?
            require(gstat)
            u = gstat(id = "z", formula = z ~ 1, locations = ~ plon + plat, data = set_xyz, set = list(idp = idp))
            xyz = predict(u, predlocs[ips, 1:2])[,1:3]
          }

          setDT(xyz)
          names( xyz) = c("plon", "plat", "z")

          xyz$z[xyz$z>ler[2]] = ler[2]
          if (ratio) xyz$z[xyz$z<ler[1]] = ler[1]

          ckey=NULL
          if (log_v){
            # create labels for legend on the real scale
            labs=as.vector(c(1,2,5)%o%10^(-4:5))
            labs=labs[which(labs>er[1]&labs<er[2])]
            ckey=list(labels=list(at=log10(labs+offset),labels=labs,cex=2))
          }

          dir.create (outloc, showWarnings=FALSE, recursive =TRUE)

          filename=file.path(outloc, paste(outfn, "png", sep="."))
          print(filename)
          png( filename=filename, width=3072, height=2304, pointsize=40, res=300 )
          lp = aegis_map( xyz, xyz.coords="planar", depthcontours=TRUE,
            pts=set_xyz[,.(plon,plat)],
            annot=y, annot.cex=4, at=datarange, col.regions=cols(length(datarange)+1),
            colpts=FALSE, corners=p$corners, display=FALSE, colorkey=ckey,
            plotlines="cfa.regions",
            isobs_sp=isobs_sp, coast_sp=coast_sp, lines_planar=lines_planar )
          print(lp)

          dev.off()

      }
    }

    return("Done")
  }
