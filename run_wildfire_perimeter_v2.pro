; Compile with .compile <full path to this file> in IDL.
; Use keyword paths if imagery is located elsewhere. No R or Python required.
pro run_wildfire_perimeter_v2, root=root, src=src, site=site, pre_file=pre_file, $
    post_file=post_file, reference_path=reference_path, clip_to_reference=clip_to_reference, $
    clip_buf_m=clip_buf_m, k_set=k_set, vote_min=vote_min, compare_k=compare_k, diagnostics=diagnostics
  compile_opt idl2
  if n_elements(root) eq 0 then $
    root='D:\fall_26\ASPRS\geochallange\envi\model_builder_understanding\testing_1'
  if n_elements(src) eq 0 then src=filepath('src_v2',root_dir=root)
  if n_elements(site) eq 0 then site='FirstPoint'
  if n_elements(reference_path) eq 0 then reference_path='NONE'
  if n_elements(clip_to_reference) eq 0 then clip_to_reference=0B
  if n_elements(clip_buf_m) eq 0 then clip_buf_m=2500.0
  if n_elements(k_set) eq 0 then k_set='4,5,6,7'
  if n_elements(vote_min) eq 0 then vote_min=3L
  if n_elements(compare_k) eq 0 then compare_k=1B
  if n_elements(diagnostics) eq 0 then diagnostics=1B
  if ~file_test(filepath('wildfire_perimeter_v2.pro',root_dir=src)) then message,'Missing V2 source in '+src
  !path=src+path_sep(/search_path)+!path
  resolve_routine,'wildfire_perimeter_v2'
  e=ENVI(/current)
  if ~obj_valid(e) then e=ENVI(/headless)
  img=filepath('GeoChallenge_'+site,root_dir=root)
  if n_elements(pre_file) eq 0 then pre_file=filepath(site+'_S2_pre.tif',root_dir=img)
  if n_elements(post_file) eq 0 then post_file=filepath(site+'_S2_post.tif',root_dir=img)
  if ~file_test(pre_file) then message,'Missing pre-fire image: '+pre_file
  if ~file_test(post_file) then message,'Missing post-fire image: '+post_file
  out_parent=filepath('envi_outputs_v2',root_dir=root)
  if ~file_test(out_parent,/directory) then file_mkdir,out_parent
  stamp=strtrim(string(long64(systime(/seconds)),format='(I20)'),2)
  outdir=filepath(site+'_'+stamp,root_dir=out_parent)
  if file_test(outdir) then message,'Run folder exists; choose a new run.'
  file_mkdir,outdir
  print,'OUTPUT DIRECTORY: ',outdir
  t=ENVITask(filepath('wildfire_perimeter_v2.task',root_dir=src))
  t.pre_raster=e.OpenRaster(pre_file) & t.post_raster=e.OpenRaster(post_file)
  t.k_set=k_set & t.vote_min=vote_min
  t.min_ha=10.0 & t.open_px=1L & t.close_px=3L
  t.thr_min=0.10 & t.thr_max=0.35 & t.seed_pctl=0.75
  t.fill_holes=1B & t.simplify_pixels=1.5
  t.n_sample=50000L & t.rand_seed=42L & t.n_start=10L & t.iter_max=100L
  t.reference_path=reference_path & t.clip_to_reference=clip_to_reference
  t.clip_buf_m=clip_buf_m & t.compare_k=compare_k & t.diagnostics=diagnostics
  t.output_dnbr_uri=filepath(site+'_dNBR.tif',root_dir=outdir)
  t.output_burn_uri=filepath(site+'_burnscar.tif',root_dir=outdir)
  t.output_detected_uri=filepath(site+'_burn_detected.shp',root_dir=outdir)
  t.output_vector_uri=filepath(site+'_burn_perimeter.shp',root_dir=outdir)
  t.Execute
  print,'SUCCESS. Outputs: ',outdir
end
