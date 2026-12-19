; WildfirePerimeterV2 - R consensus workflow port, ENVI 6.3 / IDL 9.3
; Runtime validation required. See README.

function wf2_quantile, x, p
  compile_opt idl2
  n = n_elements(x)
  if n eq 0 then message, 'Quantile requires data.'
  s = x[sort(x)]
  q = double(n-1)*p
  lo = long(floor(q))
  hi = long(ceil(q))
  return, double(s[lo]) + (q-lo)*(double(s[hi])-double(s[lo]))
end

function wf2_nd, a, b
  compile_opt idl2
  den = a+b
  out = fltarr(n_elements(a)) + !values.f_nan
  ix = where(finite(a) and finite(b) and (den ne 0), n)
  if n gt 0 then out[ix] = (a[ix]-b[ix])/den[ix]
  return, out
end

function wf2_otsu, x, tmin, tmax
  compile_opt idl2
  ; R uses hist(breaks=256), which chooses pretty breaks. Here use exactly
  ; 256 equally spaced bins after the same 0.1/99.9 percentile trimming.
  qlo = wf2_quantile(x, 0.001d)
  qhi = wf2_quantile(x, 0.999d)
  if qhi le qlo then return, float((qlo > tmin) < tmax)
  ix = where((x ge qlo) and (x le qhi), n)
  z = x[ix]
  step = (qhi-qlo)/256d
  b = long(floor((double(z)-qlo)/step)) < 255L
  h = histogram(b, min=0L, max=255L, binsize=1L)
  centers = qlo + (dindgen(256)+0.5d)*step
  prob = double(h)/total(h,/double)
  mu_t = total(prob*centers,/double)
  w = 0d & mu = 0d & best = -1d & t = qlo
  for j=0L,254L do begin
    w = w+prob[j]
    mu = mu+prob[j]*centers[j]
    if (w gt 0d) and (w lt 1d) then begin
      score = (mu_t*w-mu)^2 / (w * (1.0D0 - w))
      if score gt best then begin
        best = score
        t = centers[j]
      endif
    endif
  endfor
  return, float((t > tmin) < tmax)
end

function wf2_labels, b, eight
  compile_opt idl2
  ; Pad before labeling: LABEL_REGION ignores outermost pixels.
  dims = size(b,/dimensions)
  nx = dims[0] & ny = dims[1]
  pad = bytarr(nx+2L,ny+2L)
  pad[1:nx,1:ny] = byte(b ne 0)
  if eight then lab = label_region(pad,/all_neighbors,/ulong) $
    else lab = label_region(pad,/ulong)
  return, lab[1:nx,1:ny]
end

function wf2_focal, b, radius, is_min
  compile_opt idl2
  if radius eq 0 then return, byte(b ne 0)
  d=size(b,/dimensions)
  ; Explicit zero padding makes every original pixel an interior convolution pixel.
  r=long(radius)
  pad=lonarr(d[0]+2L*r,d[1]+2L*r)
  pad[r:r+d[0]-1L,r:r+d[1]-1L]=long(b ne 0)
  kernel=replicate(1L,2L*r+1L,2L*r+1L)
  sums=convol(pad,kernel,1L,/edge_zero)
  sums=sums[r:r+d[0]-1L,r:r+d[1]-1L]
  if ~is_min then return,byte(sums gt 0)
  pad[*]=0L
  pad[r:r+d[0]-1L,r:r+d[1]-1L]=1L
  counts=convol(pad,kernel,1L,/edge_zero)
  return,byte(sums eq counts[r:r+d[0]-1L,r:r+d[1]-1L])
end

function wf2_cleanup, cand, open_px, close_px, minpix, seeds
  compile_opt idl2
  b=wf2_focal(cand,open_px,1B)
  b=wf2_focal(b,open_px,0B)
  b=wf2_focal(b,close_px,0B)
  b=wf2_focal(b,close_px,1B)
  ; R does not reapply the water or NoData mask after morphology.
  lab = wf2_labels(b,1B)
  nreg = long(max(lab))
  if nreg eq 0 then return, b
  h = histogram(lab,min=0UL,max=ulong(nreg),binsize=1UL)
  keep = byte(h ge minpix)
  keep[0] = 0B
  hits = bytarr(nreg+1L)
    ix = where(seeds and (lab gt 0), n)
    if n gt 0 then hits[lab[ix]] = 1B
  keep = keep and hits
  dims = size(b,/dimensions)
  return, reform(keep[lab],dims[0],dims[1])
end

pro wf2_assign, x, centers, labels, best
  compile_opt idl2
  dims=size(x,/dimensions)
  n=dims[0] & nf=dims[1]
  cd=size(centers,/dimensions)
  nk=cd[0]
  labels=lonarr(n)
  best=fltarr(n)+!values.f_infinity
  for k=0L,nk-1L do begin
    dist=fltarr(n)
    for j=0L,nf-1L do dist=dist+(x[*,j]-centers[k,j])^2
    ix=where(dist lt best,ct)
    if ct gt 0 then begin
      best[ix]=dist[ix]
      labels[ix]=k
    endif
  endfor
end

function wf2_kmeans, x, sample, nk, rand_seed, n_start, iter_max
  compile_opt idl2
  ; Lloyd algorithm, not R's Hartigan-Wong. Inputs already standardized.
  dims=size(sample,/dimensions)
  ns=dims[0] & nf=dims[1]
  if ns lt nk then message,'Too few training pixels for K-means.'
  rng=long(rand_seed)
  best_sse=!values.d_infinity
  for trial=0L,n_start-1L do begin
    order=sort(randomu(rng,ns))
    centers=fltarr(nk,nf)
    for j=0L,nf-1L do centers[*,j]=sample[order[0:nk-1L],j]
    prev=lonarr(ns)-1L
    for it=0L,iter_max-1L do begin
      wf2_assign,sample,centers,lab,dist
      if total(lab ne prev) eq 0 then break
      prev=lab
      for k=0L,nk-1L do begin
        members=where(lab eq k,ct)
        if ct gt 0 then begin
          for j=0L,nf-1L do centers[k,j]=total(sample[members,j],/double)/ct
        endif else begin
          r=long(randomu(rng)*ns) < (ns-1L)
          for j=0L,nf-1L do centers[k,j]=sample[r,j]
        endelse
      endfor
    endfor
    wf2_assign,sample,centers,lab,dist
    sse=total(dist,/double)
    if sse lt best_sse then begin
      best_sse=sse
      best_centers=centers
    endif
  endfor
  wf2_assign,x,best_centers,lab,dist
  return, lab+1L
end

function wf2_read, raster
  compile_opt idl2
  raw=raster.GetData(bands=[2,3,7,8,10,11],interleave='bsq',pixel_state=state)
  n=long64(raster.ncolumns)*raster.nrows
  raw=reform(float(raw),n,6)
  state=reform(state,n,6)
  gaps=where((raw[*,3] eq 0) and (raw[*,5] eq 0),ng)
  for j=0L,5L do begin
    bad=where((state[*,j] ne 0) or ~finite(raw[*,j]),nb)
    if nb gt 0 then raw[bad,j]=!values.f_nan
    if ng gt 0 then raw[gaps,j]=!values.f_nan
  endfor
  return,raw/10000.0
end

function wf2_geotiff, e, data, spatial, ignore_value, uri
  compile_opt idl2
  temp_uri=e.GetTemporaryFilename('dat')
  r=ENVIRaster(data,uri=temp_uri,spatialref=spatial,interleave='bsq', $
    data_ignore_value=ignore_value)
  r.Save
  r.Export,uri,'TIFF',data_ignore_value=ignore_value
  return,e.OpenRaster(uri)
end

function wf2_run_k, x, sample, original, ok, burnable, nx, ny, k, thr, rand_seed, n_start, iter_max, raw_vote
  compile_opt idl2
  labels=wf2_kmeans(x,sample,k,rand_seed,n_start,iter_max)
  burn_ids=bytarr(k+1L)
  for j=1L,k do begin
    idx=where(labels eq j,ct)
    if ct gt 0 then begin
      cm=total(original[idx],/double)/ct
      print,'k=',k,' cluster=',j,' mean dNBR=',cm
      if cm gt thr then burn_ids[j]=1B
    endif
  endfor
  raw_vote=burn_ids[labels]
  full=lonarr(nx,ny)
  full[ok]=labels
  ; Pad so the 3x3 mode is evaluated at all scene edges.
  modes=lonarr(nx,ny) & best=lonarr(nx,ny)
  kernel=replicate(1L,3,3)
  for j=1L,k do begin
    pad=lonarr(nx+2L,ny+2L)
    pad[1:nx,1:ny]=long(full eq j)
    count=convol(pad,kernel,1L,/edge_zero)
    count=count[1:nx,1:ny]
    ii=where(count gt best,ct)
    if ct gt 0 then begin
      best[ii]=count[ii] & modes[ii]=j
    endif
  endfor
  ; Like R, filter labels first, then select burned classes and mask water.
  return,byte(burn_ids[modes] and reform(burnable,nx,ny))
end

function wf2_vectorize, e, b, sp, simplify_pixels, pix, uri
  compile_opt idl2
  class_meta=ENVIRasterMetadata()
  class_meta.AddItem,'classes',2L
  class_meta.AddItem,'class names',['Unclassified','Burned']
  class_meta.AddItem,'class lookup',[[0B,0B,0B],[255B,0B,0B]]
  class_raster=ENVIRaster(byte(b),uri=e.GetTemporaryFilename('dat'),spatialref=sp,metadata=class_meta)
  class_raster.Save
  vt=ENVITask('ClassificationToShapefile')
  vt.input_raster=class_raster
  vt.export_classes=['Burned']
  vt.output_method='Single Vector Layer'
  vt.apply_symbology=0B
  if simplify_pixels gt 0 then vt.output_vector_uri=e.GetTemporaryFilename('shp') $
    else vt.output_vector_uri=uri
  vt.Execute
  if simplify_pixels gt 0 then begin
    sm=ENVITask('SmoothVector')
    sm.input_vector=vt.output_vector
    sm.smooth_factor=float(simplify_pixels*pix[0])
    sm.output_vector_uri=uri
    sm.Execute
    return,sm.output_vector
  endif
  return,vt.output_vector
end

function wf2_ringarea, v
  compile_opt idl2
  dims=size(v,/dimensions)
  n=dims[1]
  ; Translate coordinates to improve cancellation for metre-projected data.
  x=double(v[0,*])-double(v[0,0])
  y=double(v[1,*])-double(v[1,0])
  x=reform(x,n) & y=reform(y,n)
  j=(lindgen(n)+1L) mod n
  return,0.5d*total(x*y[j]-y*x[j],/double)
end

pro wf2_shapes, input_uri, output_uri, sp, remove_holes, area_ha
  compile_opt idl2
  ; ESRI polygon ring convention: clockwise exterior, counterclockwise hole.
  ; Preserve record/parts structure and remove only interior rings in Step 8.
  reader=IDLffShape(input_uri)
  reader.GetProperty,n_entities=nr
  if nr le 0 then message,'Vectorization returned no polygon records.'
  writer=IDLffShape(output_uri,/update,entity_type=5)
  writer.AddAttribute,'ha',5,20,precision=6
  area_ha=0d & rec=0L
  for i=0L,nr-1L do begin
    ent=reader.GetEntity(i)
    if ent.shape_type eq 5 then begin
      v=*ent.vertices
      starts=[0L]
      if ent.n_parts gt 0 then starts=*ent.parts
      ends=[starts,ent.n_vertices]
      nv=0L & np=0L & signed=0d & exterior=0L
      outv=dblarr(2,ent.n_vertices)
      outparts=lonarr(n_elements(starts))
      for p=0L,n_elements(starts)-1L do begin
        ring=v[*,ends[p]:ends[p+1L]-1L]
        a=wf2_ringarea(ring)
        if a lt 0d then exterior=exterior+1L
        if (a ne 0d) and ((remove_holes eq 0) or (a lt 0d)) then begin
          rd=size(ring,/dimensions)
          rn=rd[1]
          outparts[np]=nv
          outv[*,nv:nv+rn-1L]=ring
          nv=nv+rn & np=np+1L & signed=signed+a
        endif
      endfor
      if exterior eq 0 then message,'Polygon ring orientation invalid; inspect vector before hole filling.'
      if np gt 0 then begin
        vv=outv[*,0:nv-1L]
        newent={IDL_SHAPE_ENTITY}
        newent.shape_type=5L
        newent.n_vertices=nv & newent.n_parts=np
        newent.vertices=ptr_new(vv) & newent.parts=ptr_new(outparts[0:np-1L])
        newent.bounds=[min(vv[0,*]),min(vv[1,*]),0d,0d,max(vv[0,*]),max(vv[1,*]),0d,0d]
        writer.PutEntity,newent
        ha=abs(signed)/10000d
        attr={attribute_0:ha}
        writer.SetAttributes,rec,attr
        area_ha=area_ha+ha & rec=rec+1L
        ptr_free,newent.vertices,newent.parts
      endif
    endif
    ptr_free,ent.vertices,ent.parts,ent.measure,ent.part_types,ent.attributes
  endfor
  obj_destroy,reader
  obj_destroy,writer
  if rec eq 0 then message,'No output polygon records.'
  prj=strmid(output_uri,0,strlen(output_uri)-4)+'.prj'
  openw,u,prj,/get_lun
  printf,u,sp.coord_sys_str
  free_lun,u
end

function wf2_mask, e, grid, vec
  compile_opt idl2
  t=ENVITask('GenerateMaskFromVector')
  t.input_raster=grid & t.input_vector=vec
  t.output_raster_uri=e.GetTemporaryFilename('dat')
  t.Execute
  raster=t.output_raster
  return,byte(raster.GetData() eq 1)
end

function wf2_scores, mapped, ref, cell_ha
  compile_opt idl2
  m=total(mapped,/double)*cell_ha & r=total(ref,/double)*cell_ha
  c=total(mapped and ref,/double)*cell_ha
  u=total(mapped or ref,/double)*cell_ha
  prec=!values.d_nan & recall=!values.d_nan & iou=!values.d_nan
  if m gt 0d then prec=c/m
  if r gt 0d then recall=c/r
  if u gt 0d then iou=c/u
  return,[m,r,c,u,m-c,r-c,prec,recall,iou]
end

pro wf2_csvrow, unit, label, scores
  compile_opt idl2
  line=label
  for j=0L,n_elements(scores)-1L do begin
    val='NA'
    if finite(scores[j]) then val=strtrim(string(scores[j],format='(F22.8)'),2)
    line=line+','+val
  endfor
  printf,unit,line
  print,line
end

pro wf2_checkpath, uri, ext
  compile_opt idl2
  if strlen(uri) lt 5 then message,'Missing output URI.'
  if strlowcase(strmid(uri,strlen(uri)-4)) ne ext then message,'Invalid output extension: '+uri
  if file_test(uri) then message,'Output already exists: '+uri
  if ext eq '.shp' then begin
    base=strmid(uri,0,strlen(uri)-4)
    exts=['.dbf','.shx','.prj']
    for j=0L,2L do if file_test(base+exts[j]) then message,'Existing sidecar: '+base+exts[j]
  endif
end

pro wf2_paint, rgb, mask, color
  compile_opt idl2
  idx=where(mask ne 0,ct)
  if ct gt 0 then begin
    for c=0L,2L do rgb[3L*idx+c]=color[c]
  endif
end

function wf2_panel, mask, on_color, off_color
  compile_opt idl2
  d=size(mask,/dimensions)
  rgb=bytarr(3,d[0],d[1])
  for c=0L,2L do rgb[c,*,*]=off_color[c]
  wf2_paint,rgb,mask,on_color
  return,rgb
end

function wf2_outline, b
  compile_opt idl2
  return,byte(b and ~wf2_focal(b,1L,1B))
end

pro wf2_quicklooks, prefix, pre_gap, post_gap, d2, det, fin, ref, has_ref
  compile_opt idl2
  ; Simple RGB quicklooks (no axes/text); diagnostic GeoTIFFs retain geography.
  ; Downsample for display only. The numerical model always uses full resolution.
  d=size(d2,/dimensions)
  stride=long(ceil(double(max(d))/1200d)) > 1L
  sx=lindgen(long(ceil(double(d[0])/stride)))*stride
  sy=lindgen(long(ceil(double(d[1])/stride)))*stride
  pg=reform(pre_gap,d[0],d[1]) & qg=reform(post_gap,d[0],d[1])
  pg=pg[sx,*] & pg=pg[*,sy]
  qg=qg[sx,*] & qg=qg[*,sy]
  dd=d2[sx,*] & dd=dd[*,sy]
  dm=det[sx,*] & dm=dm[*,sy]
  fm=fin[sx,*] & fm=fm[*,sy]
  if has_ref then begin
    rm=ref[sx,*] & rm=rm[*,sy]
  endif else rm=bytarr(n_elements(sx),n_elements(sy))
  nx=n_elements(sx) & ny=n_elements(sy)
  if (nx lt 2) or (ny lt 2) then begin
    print,'Quicklooks skipped: display grid too small.'
    return
  endif
  a=wf2_panel(pg,[214B,39B,40B],[183B,228B,167B])
  b=wf2_panel(qg,[214B,39B,40B],[183B,228B,167B])
  wf2_paint,a,wf2_outline(rm),[0B,0B,0B]
  wf2_paint,b,wf2_outline(rm),[0B,0B,0B]
  rgb=bytarr(3,2L*nx+4L,ny)+255B
  rgb[*,0:nx-1L,*]=a & rgb[*,nx+4L:2L*nx+3L,*]=b
  write_png,prefix+'_fig1_data_gaps.png',rgb
  z=fltarr(nx,ny)
  ix=where(finite(dd),ct)
  if ct gt 0 then z[ix]=((dd[ix]+0.1)/0.8 > 0.0) < 1.0
  rgb=bytarr(3,nx,ny)
  rgb[0,*,*]=byte(35.0+215.0*z)
  rgb[1,*,*]=byte(90.0+100.0*z)
  rgb[2,*,*]=byte(160.0-125.0*z)
  wf2_paint,rgb,~finite(dd),[230B,230B,230B]
  wf2_paint,rgb,wf2_outline(dm),[255B,255B,0B]
  wf2_paint,rgb,wf2_outline(fm),[0B,255B,255B]
  wf2_paint,rgb,wf2_outline(rm),[255B,0B,0B]
  write_png,prefix+'_fig2_dnbr_perimeters.png',rgb
  a=wf2_panel(dm,[178B,34B,34B],[245B,245B,245B])
  b=wf2_panel(fm,[178B,34B,34B],[245B,245B,245B])
  c=wf2_panel(dm,[178B,34B,34B],[245B,245B,245B])
  wf2_paint,c,fm and ~dm,[242B,183B,1B]
  wf2_paint,a,wf2_outline(rm),[0B,0B,0B]
  wf2_paint,b,wf2_outline(rm),[0B,0B,0B]
  wf2_paint,c,wf2_outline(rm),[0B,0B,0B]
  rgb=bytarr(3,3L*nx+8L,ny)+255B
  rgb[*,0:nx-1L,*]=a & rgb[*,nx+4L:2L*nx+3L,*]=b
  rgb[*,2L*nx+8L:3L*nx+7L,*]=c
  write_png,prefix+'_fig3_detected_vs_final.png',rgb
  if has_ref then begin
    rgb=wf2_panel(rm and ~fm,[214B,39B,40B],[245B,245B,245B])
    wf2_paint,rgb,fm and ~rm,[230B,159B,0B]
    wf2_paint,rgb,wf2_outline(rm),[0B,0B,0B]
    write_png,prefix+'_fig4_missed_extra.png',rgb
  endif
end

pro wildfire_perimeter_v2, pre_raster=pre_raster, post_raster=post_raster, $
    k_set=k_set, vote_min=vote_min, min_ha=min_ha, open_px=open_px, close_px=close_px, $
    thr_min=thr_min, thr_max=thr_max, seed_pctl=seed_pctl, fill_holes=fill_holes, $
    simplify_pixels=simplify_pixels, n_sample=n_sample, rand_seed=rand_seed, $
    n_start=n_start, iter_max=iter_max, reference_path=reference_path, $
    clip_to_reference=clip_to_reference, clip_buf_m=clip_buf_m, compare_k=compare_k, $
    diagnostics=diagnostics, output_dnbr_uri=output_dnbr_uri, output_burn_uri=output_burn_uri, $
    output_detected_uri=output_detected_uri, output_vector_uri=output_vector_uri, $
    result_dnbr=output_dnbr, result_burn=output_burn, result_detected=output_detected, result_vector=output_vector
  compile_opt idl2
  e=ENVI(/current)
  if ~obj_valid(e) then message,'Start ENVI before running the task.'
  if n_elements(k_set) eq 0 then k_set='4,5,6,7'
  if n_elements(vote_min) eq 0 then vote_min=3L
  if n_elements(min_ha) eq 0 then min_ha=10.0
  if n_elements(open_px) eq 0 then open_px=1L
  if n_elements(close_px) eq 0 then close_px=3L
  if n_elements(thr_min) eq 0 then thr_min=0.10
  if n_elements(thr_max) eq 0 then thr_max=0.35
  if n_elements(seed_pctl) eq 0 then seed_pctl=0.75
  if n_elements(fill_holes) eq 0 then fill_holes=1B
  if n_elements(simplify_pixels) eq 0 then simplify_pixels=1.5
  if n_elements(n_sample) eq 0 then n_sample=50000L
  if n_elements(rand_seed) eq 0 then rand_seed=42L
  if n_elements(n_start) eq 0 then n_start=10L
  if n_elements(iter_max) eq 0 then iter_max=100L
  if n_elements(reference_path) eq 0 then reference_path='NONE'
  if n_elements(clip_to_reference) eq 0 then clip_to_reference=0B
  if n_elements(clip_buf_m) eq 0 then clip_buf_m=2500.0
  if n_elements(compare_k) eq 0 then compare_k=1B
  if n_elements(diagnostics) eq 0 then diagnostics=1B
  ks=long(strsplit(k_set,',',/extract))
  nk=n_elements(ks)
  if (nk lt 1) or (nk gt 20) then message,'Provide 1 to 20 K values.'
  if (min(ks) lt 2) or (max(ks) gt 20) then message,'K values must be 2 to 20.'
  if n_elements(uniq(ks,sort(ks))) ne nk then message,'Duplicate K values are not allowed.'
  if (vote_min lt 1) or (vote_min gt nk) then message,'Vote minimum must be between 1 and number of K runs.'
  if (thr_min gt thr_max) or (min_ha lt 0) or (open_px lt 0) or (close_px lt 0) or $
    (seed_pctl le 0) or (seed_pctl ge 1) or (simplify_pixels lt 0) or (clip_buf_m lt 0) or $
    (n_sample lt max(ks)) or (n_start lt 1) or (iter_max lt 1) then message,'Invalid parameters.'
  if (pre_raster.nbands ne 12) or (post_raster.nbands ne 12) then $
    message,'Expected two 12-band Sentinel-2 images in the R script band order.'
  nx=pre_raster.ncolumns & ny=pre_raster.nrows
  if (nx ne post_raster.ncolumns) or (ny ne post_raster.nrows) then $
    message,'Input grids differ in dimensions. Align before running.'
  sp=pre_raster.spatialref & sq=post_raster.spatialref
  if (~obj_valid(sp)) or (~obj_valid(sq)) then message,'Missing spatial reference.'
  if (obj_class(sp) ne 'ENVISTANDARDRASTERSPATIALREF') or $
    (obj_class(sq) ne 'ENVISTANDARDRASTERSPATIALREF') then message,'Standard map projection required.'
  wkt=strlowcase(sp.coord_sys_str)
  if sp.coord_sys_str ne sq.coord_sys_str then message,'CRS mismatch; align inputs first.'
  if (strpos(wkt,'projcs') lt 0) and (strpos(wkt,'projcrs') lt 0) then $
    message,'Projected CRS with metre units required.'
  ; Check final projected unit (not an earlier geographic angular unit).
  if ~stregex(wkt,'(unit|lengthunit)\["(meter|metre|meters|metres)",[ ]*1([.]0*)?\]',/boolean) then $
    message,'Expected metre-based projected coordinates; reproject or check CRS.'
  pix=abs(double(sp.pixel_size))
  if max(abs(pix-abs(double(sq.pixel_size)))) gt 1d-6 then message,'Pixel sizes differ.'
  fx=[0d,double(nx-1L),0d] & fy=[0d,0d,double(ny-1L)]
  sp.ConvertFileToMap,fx,fy,px,py
  sq.ConvertFileToMap,fx,fy,qx,qy
  if max(abs([px-qx,py-qy])) gt 1d-5*min(pix) then message,'Pixel grids are not aligned.'
  cell_ha=pix[0]*pix[1]/10000d
  minpix=long(ceil(min_ha/cell_ha)) > 1L
  pre_input=pre_raster & post_input=post_raster
  has_ref=(strtrim(reference_path,2) ne '') and (strupcase(strtrim(reference_path,2)) ne 'NONE')
  if clip_to_reference and ~has_ref then message,'Reference cropping needs a reference shapefile.'
  if has_ref then begin
    if ~file_test(reference_path) then message,'Reference file not found: '+reference_path
    rv=e.OpenVector(reference_path)
    if rv.record_type ne 'Polygon' then message,'Reference must be a polygon shapefile.'
    rt=ENVITask('ReprojectVector')
    rt.input_vector=rv
    rt.coord_sys=ENVICoordSys(coord_sys_str=sp.coord_sys_str)
    rt.output_vector_uri=e.GetTemporaryFilename('shp')
    rt.Execute
    rv=rt.output_vector
    if clip_to_reference then begin
      extent=double(rv.data_range)+double(clip_buf_m)*[-1d,-1d,1d,1d]
      mx=[extent[0],extent[2],extent[0],extent[2]]
      my=[extent[1],extent[1],extent[3],extent[3]]
      sp.ConvertMapToFile,mx,my,cx,cy
      ; Round to nearest cell boundary, intersect with input grid (terra crop snap=near).
      x0=(long(round(min(cx)+0.5d)) > 0L)
      y0=(long(round(min(cy)+0.5d)) > 0L)
      x1=((long(round(max(cx)+0.5d))-1L) < (nx-1L))
      y1=((long(round(max(cy)+0.5d))-1L) < (ny-1L))
      if (x0 gt x1) or (y0 gt y1) then message,'Reference extent does not intersect imagery.'
      rect=[x0,y0,x1,y1]
      pre_input=ENVISubsetRaster(pre_raster,sub_rect=rect)
      post_input=ENVISubsetRaster(post_raster,sub_rect=rect)
      sp=pre_input.spatialref & nx=pre_input.ncolumns & ny=pre_input.nrows
      print,'Reference crop buffer (m): ',clip_buf_m,' pixel rectangle: ',rect
    endif
  endif
  wf2_checkpath,output_dnbr_uri,'.tif'
  wf2_checkpath,output_burn_uri,'.tif'
  wf2_checkpath,output_detected_uri,'.shp'
  wf2_checkpath,output_vector_uri,'.shp'
  if output_dnbr_uri eq output_burn_uri then message,'Raster filenames must differ.'
  if output_detected_uri eq output_vector_uri then message,'Vector filenames must differ.'
  prefix=strmid(output_vector_uri,0,strlen(output_vector_uri)-4)
  diag_uris=prefix+['_votes.tif','_data_gaps.tif','_detected_mask.tif','_added_mask.tif','_errors.tif']
  if diagnostics then begin
    if (total(diag_uris eq output_dnbr_uri) gt 0) or (total(diag_uris eq output_burn_uri) gt 0) then $
      message,'Main raster filename conflicts with diagnostic filename.'
    for j=0L,3L do wf2_checkpath,diag_uris[j],'.tif'
    if has_ref then wf2_checkpath,diag_uris[4],'.tif'
  endif
  if diagnostics then begin
    figs=prefix+['_fig1_data_gaps.png','_fig2_dnbr_perimeters.png','_fig3_detected_vs_final.png','_fig4_missed_extra.png']
    for j=0L,2L do if file_test(figs[j]) then message,'Existing quicklook: '+figs[j]
    if has_ref and file_test(figs[3]) then message,'Existing quicklook: '+figs[3]
  endif
  acc_uri=prefix+'_accuracy.csv' & cmp_uri=prefix+'_k_comparison.csv'
  if has_ref then begin
    if file_test(acc_uri) then message,'Existing accuracy CSV: '+acc_uri
    if compare_k and (nk gt 1) and file_test(cmp_uri) then message,'Existing comparison CSV: '+cmp_uri
  endif
  print,'Step 1 grid: ',nx,ny,' cell hectares: ',cell_ha
  pre=wf2_read(pre_input) & post=wf2_read(post_input)
  pre_gap=byte(~finite(pre[*,3])) & post_gap=byte(~finite(post[*,3]))
  nbr_pre=wf2_nd(pre[*,3],pre[*,5]) & nbr_post=wf2_nd(post[*,3],post[*,5])
  dnbr=nbr_pre-nbr_post
  wp=wf2_nd(pre[*,0],pre[*,4]) & wq=wf2_nd(post[*,0],post[*,4])
  burnable=byte(finite(wp) and finite(wq) and (wp le 0) and (wq le 0))
  idx=where(burnable and finite(dnbr),ct)
  if ct lt 2 then message,'Insufficient valid non-water dNBR pixels.'
  thr=wf2_otsu(dnbr[idx],thr_min,thr_max)
  print,'Step 3 Otsu threshold: ',thr
  dndvi=wf2_nd(pre[*,2],pre[*,1])-wf2_nd(post[*,2],post[*,1])
  dnbr2=wf2_nd(pre[*,4],pre[*,5])-wf2_nd(post[*,4],post[*,5])
  dswir=post[*,5]-pre[*,5]
  ok=where(burnable and finite(dnbr) and finite(dndvi) and finite(dnbr2) and $
      finite(dswir) and finite(nbr_post) and finite(post[*,3]),nok)
  if nok lt max(ks) then message,'Too few complete feature pixels.'
  x=fltarr(nok,6)
  x[*,0]=dnbr[ok] & x[*,1]=dndvi[ok] & x[*,2]=dnbr2[ok]
  x[*,3]=dswir[ok] & x[*,4]=nbr_post[ok] & x[*,5]=post[ok,3]
  original=dnbr[ok]
  pre=0 & post=0 & dndvi=0 & dnbr2=0 & dswir=0
  rng=long(rand_seed)
  ns=nok < long(n_sample)
  order=sort(randomu(rng,nok))
  sample_idx=order[0:ns-1L]
  sample=fltarr(ns,6)
  for j=0L,5L do begin
    v=x[sample_idx,j]
    mu=total(v,/double)/ns
    sd=sqrt(total((double(v)-mu)^2,/double)/(ns-1L))
    if sd le 1d-12 then message,'Zero-variance feature; R scale would be undefined.'
    x[*,j]=(x[*,j]-mu)/sd
    sample[*,j]=x[sample_idx,j]
  endfor
  raw_votes=bytarr(nok) & votes=bytarr(nx,ny)
  store_k=has_ref and compare_k and (nk gt 1)
  if store_k then individual=bytarr(nx,ny,nk)
  seed_each=dblarr(nk)+!values.d_nan
  for j=0L,nk-1L do begin
    mask=wf2_run_k(x,sample,original,ok,burnable,nx,ny,ks[j],thr,rand_seed,n_start,iter_max,raw_vote)
    raw_votes=raw_votes+raw_vote & votes=votes+mask
    if store_k then individual[*,*,j]=mask
    idx=where(raw_vote,ct)
    if ct gt 0 then seed_each[j]=wf2_quantile(original[idx],seed_pctl)
    print,'Step 5 k=',ks[j],' raw burn pixels: ',ct
  endfor
  x=0 & sample=0
  idx=where(raw_votes ge vote_min,ct)
  if ct eq 0 then message,'No pixel passed the raw consensus vote.'
  seed_thr=wf2_quantile(original[idx],seed_pctl)
  print,'Step 6 consensus seed threshold: ',seed_thr
  cand=byte(votes ge vote_min)
  d2=reform(dnbr,nx,ny)
  seeds=byte(finite(d2) and (d2 gt seed_thr) and cand)
  b=wf2_cleanup(cand,open_px,close_px,minpix,seeds)
  if total(b,/double) eq 0 then message,'No burned region survived cleanup.'
  print,'Step 7 raster burn ha: ',total(b,/double)*cell_ha
  tmp=wf2_vectorize(e,b,sp,simplify_pixels,pix,e.GetTemporaryFilename('shp'))
  wf2_shapes,tmp.uri,output_detected_uri,sp,0B,detected_ha
  output_detected=e.OpenVector(output_detected_uri)
  print,'Step 7 detected polygon area (ha): ',detected_ha
  wf2_shapes,output_detected_uri,output_vector_uri,sp,fill_holes,final_ha
  output_vector=e.OpenVector(output_vector_uri)
  print,'Step 8 final polygon area (ha): ',final_ha
  ; Rasterize BOTH vector products to an unmasked grid for comparison and output.
  grid=ENVIRaster(bytarr(nx,ny),uri=e.GetTemporaryFilename('dat'),spatialref=sp)
  grid.Save
  det=wf2_mask(e,grid,output_detected)
  fin=wf2_mask(e,grid,output_vector)
  nodata=where(~finite(d2),ct)
  d_out=d2
  if ct gt 0 then d_out[nodata]=-9999.0
  output_dnbr=wf2_geotiff(e,d_out,sp,-9999.0,output_dnbr_uri)
  ; 0/1 final geometric extent; an enclosed unobserved cell may legitimately be 1.
  output_burn=wf2_geotiff(e,fin,sp,255B,output_burn_uri)
  if diagnostics then begin
    r=wf2_geotiff(e,votes,sp,255B,diag_uris[0])
    gaps=reform(pre_gap+2B*post_gap,nx,ny)
    r=wf2_geotiff(e,gaps,sp,255B,diag_uris[1])
    r=wf2_geotiff(e,det,sp,255B,diag_uris[2])
    r=wf2_geotiff(e,byte(fin and ~det),sp,255B,diag_uris[3])
  endif
  ref=bytarr(nx,ny)
  if has_ref then begin
    ref=wf2_mask(e,grid,rv)
    header='stage,mapped_ha,reference_ha,correct_ha,union_ha,extra_ha,missed_ha,precision,recall,IoU'
    openw,u,acc_uri,/get_lun
    printf,u,header
    wf2_csvrow,u,'Step 7 - detected burn area',wf2_scores(det,ref,cell_ha)
    final_scores=wf2_scores(fin,ref,cell_ha)
    wf2_csvrow,u,'Step 8 - final fire perimeter',final_scores
    free_lun,u
    print,'Reference area with no image data (ha): ',total((~finite(d2)) and ref,/double)*cell_ha
    if compare_k and (nk gt 1) then begin
      openw,u,cmp_uri,/get_lun
      printf,u,header
      for j=0L,nk-1L do begin
        scores=dblarr(9)+!values.d_nan
        if finite(seed_each[j]) then begin
          kmask=reform(individual[*,*,j],nx,ny)
          kseed=byte(finite(d2) and (d2 gt seed_each[j]) and kmask)
          kb=wf2_cleanup(kmask,open_px,close_px,minpix,kseed)
          if total(kb,/double) gt 0 then begin
            kv=wf2_vectorize(e,kb,sp,simplify_pixels,pix,e.GetTemporaryFilename('shp'))
            ku=e.GetTemporaryFilename('shp')
            wf2_shapes,kv.uri,ku,sp,fill_holes,ka
            kf=e.OpenVector(ku)
            scores=wf2_scores(wf2_mask(e,grid,kf),ref,cell_ha)
          endif
        endif
        wf2_csvrow,u,'k='+strtrim(string(ks[j]),2),scores
      endfor
      wf2_csvrow,u,'Consensus',final_scores
      free_lun,u
    endif
    if diagnostics then begin
      err=byte(ref and ~fin)+2B*byte(fin and ~ref)
      r=wf2_geotiff(e,err,sp,255B,diag_uris[4])
    endif
  endif
  if diagnostics then wf2_quicklooks,prefix,pre_gap,post_gap,d2,det,fin,ref,has_ref
  print,'COMPLETE: ',output_vector_uri
end
