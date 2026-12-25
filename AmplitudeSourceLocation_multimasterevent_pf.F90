program AmplitudeSourceLocation_multimasterevent_pf
  !!Relative amplitude source location (master event) method using multiple reference events
  !!using depth-dependent 1D velocity structure, 3D heterogeneous attenuation structure
  !!Author   : Masashi Ogiso (masashi.ogiso@gmail.com)
  !!Copyright: (c) Masashi Ogiso 2026
  !!License  : MIT License (https://opensource.org/licenses/MIT)

  !!-DWIN: use win-formatted waveform file for input
  !!-DSAC: use sac-formatted(binary) waveform file  for input
  !!default: txt format

  !!use multiple master event, no traveltime table
  !!use particlefilter for searching best location

  use nrtype,               only : dp
  use constants,            only : rad2deg, deg2rad, pi, r_earth
  use set_velocity_model,   only : set_velocity
  use linear_interpolation, only : linear_interpolation_1d, linear_interpolation_2d, linear_interpolation_3d, &
  &                                block_interpolation_3d
  use greatcircle,          only : greatcircle_dist
  use grdfile_io,           only : read_grdfile_2d
  use raybending,           only : pseudobending3D
  use particlefilter_functions
  use random_number
  use xorshift1024star
  use sort
  use itoa

#if defined (WIN)
  use m_win
  use m_winch
#endif

#if defined (SAC)
  use read_sacfile,         only : read_sachdr, read_sacdata
#endif

#if defined (MKL)
  use lapack95
#else
  use f95_lapack
#endif

  implicit none

  type location
    real(kind = dp) :: lon, lat, xeast, ynorth, depth, vel, qinv, stderr_x, stderr_y, stderr_depth
  end type location
  !type evsourceamp
  !  real(kind = dp) :: sourceamp, stderr_sourceamp
  !  integer         :: evindex
  !end type evsourceamp

  integer,            parameter :: wavetype = 2          !!1 for P-wave, 2 for S-wave
  integer,            parameter :: nsta_use_minimum = 5
  real(kind = dp),    parameter :: snratio_accept = 0.0_dp
  real(kind = dp),    parameter :: damp_weight = 0.1_dp
  !!Range for velocity and attenuation structure
  !!whole Japan
  real(kind = dp),    parameter :: lon_str_w = 122.0_dp, lon_str_e = 150.0_dp
  real(kind = dp),    parameter :: lat_str_s =  23.0_dp, lat_str_n = 46.0_dp
  real(kind = dp),    parameter :: z_str_min =  -3.0_dp, z_str_max = 100.0_dp
  real(kind = dp),    parameter :: dlon_str  =   0.1_dp, dlat_str  = 0.1_dp, dz_str = 1.0_dp
  integer,            parameter :: nlon_str  = int((lon_str_e - lon_str_w) / dlon_str) + 1
  integer,            parameter :: nlat_str  = int((lat_str_n - lat_str_s) / dlat_str) + 1
  integer,            parameter :: nz_str    = int((z_str_max - z_str_min) / dz_str)   + 1

#if defined (WIN) /* use win-format waveform file for input waveforms */
  real(kind = dp),    parameter   :: order = 1.0e+6_dp
  real(kind = dp),    allocatable :: sampling(:), begin(:)
  real(kind = dp),    allocatable :: waveform_obs(:, :)
  integer,            allocatable :: ikey(:), sampling_int(:), waveform_obs_int(:, :), npts_win(:, :), npts(:)
  character(len = 4), allocatable :: st_winch(:)
  type(winch__hdr),   allocatable :: chtbl(:)
  integer                         :: nsec, tim
  character(len = 129)            :: win_filename, win_chfilename
  character(len = 10)             :: cmpnm
#endif

#if defined (SAC) /* use sac-format wavefome files (NVHDR=6) */
#if defined (TESTDATA)
  real(kind = dp),    parameter   :: order = 1.0_dp
#else
  real(kind = dp),    parameter   :: order = 1.0_dp
#endif
  character(len = 3), parameter   :: sacfile_extension = "sac"
  real(kind = dp),    allocatable :: waveform_obs(:, :)
  real(kind = dp),    allocatable :: begin(:), sampling(:), stime(:)
  integer,            allocatable :: npts(:)
  character(len = 129)            :: sacfile, sacfile_index
  character(len = 10)             :: cmpnm
#endif

  real(kind = dp),    allocatable :: stlon(:), stlat(:), stdp(:), ttime_cor(:, :)
  character(len = 6), allocatable :: stname(:)
  logical,            allocatable :: use_flag(:), use_flag_tmp(:)
  character(len = 10)             :: freq_t

#if defined (WIN) || defined (SAC)
  real(kind = dp)                 :: ot_begin, ot_end, ot_shift, ot_tmp, rms_tw, amp_avg
  character(len = 10)             :: ot_begin_t, ot_end_t, ot_shift_t, rms_tw_t
#endif

  !!bandpass filter
  real(kind = dp),    parameter   :: ap = 0.5_dp, as = 5.0_dp
  real(kind = dp),    allocatable :: h(:)
  character(len = 6)              :: fl_t, fh_t, fs_t
  real(kind = dp)                 :: fl, fh, fs, gn, c
  integer                         :: m, n

  real(kind = dp),    parameter :: alt_to_depth = -1.0e-3_dp
  real(kind = dp),    parameter :: huge = 1.0e+38_dp

  type(location),     allocatable :: evloc_master(:), evloc_sub(:)
  !type(evsourceamp),  allocatable :: evamp_sub(:, :)
  real(kind = dp),    allocatable :: evamp_sub(:)

  real(kind = dp)               :: velocity(1 : nlon_str, 1 : nlat_str, 1 : nz_str, 1 : 2), &
  &                                qinv(1 : nlon_str, 1 : nlat_str, 1 : nz_str, 1 : 2), &
  &                                val_2d(1 : 2, 1 : 2), val_3d(1 : 2, 1 : 2, 1 : 2), &
  &                                xgrid(1 : 2), ygrid(1 : 2), zgrid(1 : 2), normal_vector(1 : 3) 
  real(kind = dp),  allocatable :: topography(:, :), lon_topo(:), lat_topo(:)
  real(kind = dp),  allocatable :: obsamp_master(:, :), obsamp_sub(:, :), obsamp_noise(:), &
  &                                hypodist(:, :), ray_azinc(:, :, :), evdist_master(:), log_evamp_master_ratio(:)
  real(kind = dp)               :: epdist, epdelta, mean_lon, mean_lat, mean_depth, &
  &                                ttime_tmp, matrix_const, log_masterevent_sourceamp, siteamp_tmp, &
  &                                stderr_logamp, stderr_lon, stderr_lat, stderr_depth
  real(kind = dp)               :: topography_interpolate, dlon_topo, dlat_topo, freq
  integer                       :: nlon_topo, nlat_topo, nsta, nsubevent, lon_index, lat_index, z_index, &
  &                                i, j, k, ii, jj, kk, evindex_tmp, icount, nsta_use, ios, time_index, nev_master, &
  &                                unitnum, outunit
  character(len = 129)          :: topo_grd, station_param, masterevent_param, subevent_param, resultfile, &
  &                                masterevent_sourceampfile, particle_outfile
  character(len = 4)            :: cindex

  !!Psuedobending parameters
  integer,                parameter :: ndiv_raypath = 10
  integer,                parameter :: nraypath_ini = 4
  real(kind = dp)                   :: raypath_lon((nraypath_ini - 1) * 2 ** ndiv_raypath + 1), &
  &                                    raypath_lat((nraypath_ini - 1) * 2 ** ndiv_raypath + 1), &
  &                                    raypath_dep((nraypath_ini - 1) * 2 ** ndiv_raypath + 1)
  integer                           :: nraypath

  !!particlefilter parameters
  integer,               parameter  :: nparticle = 1000, niteration = 3, iteration_count_max = 10
  real(kind = dp),       parameter  :: stddev_amp = 0.1_dp, stddev_lonlat = 0.005_dp, stddev_depth = 0.1_dp, &
  &                                    particle_lon_w = 143.9_dp, particle_lon_e = 144.2_dp, &
  &                                    particle_lat_s = 43.3_dp, particle_lat_n = 43.5_dp, &
  &                                    particle_depth_min = -1.0_dp, particle_depth_max = 5.0_dp, &
  &                                    c0 = 0.5_dp, c1 = 2.0_dp, k0 = 1.0_dp
  type(location)                    :: particle_loc(1 : nparticle), particle_newloc(1 : nparticle)
  real(kind = dp)                   :: likelihood_particle(1 : nparticle), log_sourceamp_particle(1 : nparticle), &
  &                                    particle_probability(1 : nparticle)
  real(kind = dp)                   :: kahan_val1, kahan_val2, residual, likelihood_tmp, likelihood_sum_tmp, &
  &                                    maxval_likelihood_particle, rnd, rnd1, rnd2, normalize_likelihood
  real(kind = dp), allocatable      :: log_sourceamp_tmp(:)
  integer                           :: max_likelihood_loc(1), iteration_count, particlefilter_search_count
  type(xorshift1024star_state)      :: randomnumber_status


  icount = iargc()

#if defined (WIN)
  if(icount .ne. 15) then
    write(0, '(a)', advance = "no") "usage: ./asl_multimasterevent_pf "
    write(0, '(a)', advance = "no") "(topography_grd) (station_param_file) (masterevent_param_file) "
    write(0, '(a)', advance = "no") "(masterevent_sourceamp_file) (win_waveform) (win_chfile) "
    write(0, '(a)', advance = "no") "(component name) (fl) (fh) (fs) (ot_begin) (ot_end) (ot_shift) (rms_time_window_length) "
    write(0, '(a)')                 "(result_file)"
    error stop
  endif
  call getarg(1,  topo_grd)
  call getarg(2,  station_param)
  call getarg(3,  masterevent_param)
  call getarg(4,  masterevent_sourceampfile)
  call getarg(5,  win_filename)
  call getarg(6,  win_chfilename)
  call getarg(7,  cmpnm)
  call getarg(8,  fl_t)        ; read(fl_t, *) fl
  call getarg(9,  fh_t)        ; read(fh_t, *) fh
  call getarg(10, fs_t)        ; read(fs_t, *) fs
  call getarg(11, ot_begin_t)  ; read(ot_begin_t, *) ot_begin
  call getarg(12, ot_end_t)    ; read(ot_end_t, *) ot_end
  call getarg(13, ot_shift_t)  ; read(ot_shift_t, *) ot_shift
  call getarg(14, rms_tw_t)    ; read(rms_tw_t, *) rms_tw
  call getarg(15, resultfile)
#elif defined (SAC)
  if(icount .ne. 14) then
    write(0, '(a)', advance = "no") "usage: ./asl_multimasterevent_pf "
    write(0, '(a)', advance = "no") "(topography_grd) (station_param_file) (masterevent_param_file) "
    write(0, '(a)', advance = "no") "(masterevent_sourceamp_file) (sacfile_index) "
    write(0, '(a)', advance = "no") "(component_name) (fl) (fh) (fs) (ot_begin) (ot_end) (ot_shift) (rms_time_window_length) "
    write(0, '(a)')                 "(result_file)"
    error stop
  endif
  call getarg(1,  topo_grd)
  call getarg(2,  station_param)
  call getarg(3,  masterevent_param)
  call getarg(4,  masterevent_sourceampfile)
  call getarg(5,  sacfile_index)
  call getarg(6,  cmpnm)
  call getarg(7,  fl_t)        ; read(fl_t, *) fl
  call getarg(8,  fh_t)        ; read(fh_t, *) fh
  call getarg(9,  fs_t)        ; read(fs_t, *) fs
  call getarg(10, ot_begin_t)  ; read(ot_begin_t, *) ot_begin
  call getarg(11, ot_end_t)    ; read(ot_end_t, *) ot_end
  call getarg(12, ot_shift_t)  ; read(ot_shift_t, *) ot_shift
  call getarg(13, rms_tw_t)    ; read(rms_tw_t, *) rms_tw
  call getarg(14, resultfile)
#else
  if(icount .ne. 7) then
    write(0, '(a)', advance = "no") "usage: ./asl_multimasterevent_pf "
    write(0, '(a)', advance = "no") "(topography_grd) (station_param_file) (masterevent_param_file) "
    write(0, '(a)', advance = "no") "(masterevent_sourceamp_file) "
    write(0, '(a)')                 "(subevent_param_file) (frequency) (result_file)"
    error stop
  endif
  call getarg(1, topo_grd)
  call getarg(2, station_param)
  call getarg(3, masterevent_param)
  call getarg(4, masterevent_sourceampfile)
  call getarg(5, subevent_param)
  call getarg(6, freq_t)      ; read(freq_t, *) freq
  call getarg(7, resultfile)
#endif

#if defined (DAMPED)
  write(0, '(a)') "-DDAMPED set"
#endif

#if defined (WIN) || defined (SAC)
  write(0, '(a, 3(f5.2, 1x))') "Bandpass filter parameter fl, fh, fs (Hz) = ", fl, fh, fs
  freq = (fl + fh) * 0.5_dp
#endif

  call state_init_self(randomnumber_status)

  !!set velocity/attenuation structure
  call set_velocity(z_str_min, dz_str, velocity, qinv)

  !!read topography file (netcdf grd format)
  call read_grdfile_2d(topo_grd, lon_topo, lat_topo, topography)
  nlon_topo = ubound(lon_topo, 1)
  nlat_topo = ubound(lat_topo, 1)
  dlon_topo = lon_topo(2) - lon_topo(1)
  dlat_topo = lat_topo(2) - lat_topo(1)
  topography(1 : nlon_topo, 1 : nlat_topo) = topography(1 : nlon_topo, 1 : nlat_topo) * alt_to_depth

  !!read station parameter
  open(newunit = unitnum, file = station_param)
  nsta = 0
  do
    read(unitnum, *, iostat = ios)
    if(ios .ne. 0) exit
    nsta = nsta + 1
  enddo
  if(nsta .lt. 4) then
    close(unitnum)
    write(0, '(a)') "Number of stations, nsta, should be larger than 4"
    error stop
  endif
  rewind(unitnum)
  allocate(stlon(1 : nsta), stlat(1 : nsta), stdp(1 : nsta), stname(1 : nsta), ttime_cor(1 : nsta, 1 : 2), &
  &        use_flag(1 : nsta), use_flag_tmp(1 : nsta), obsamp_noise(1 : nsta))
  nsta_use = 0
  do i = 1, nsta
    read(unitnum, *) stlon(i), stlat(i), stdp(i), stname(i), use_flag(i), &
    &           ttime_cor(i, 1), ttime_cor(i, 2), siteamp_tmp, obsamp_noise(i)
    write(0, '(a, i0, a, f9.4, a, f8.4, a, f6.3, 1x, a7, l2)') &
    &     "station(", i, ") lon(deg) = ", stlon(i), &
    &                     " lat(deg) = ", stlat(i), " depth(km) = ", stdp(i), &
    &                       trim(stname(i)), use_flag(i)
    if(use_flag(i) .eqv. .true.) nsta_use = nsta_use + 1
  enddo
  close(unitnum)
  if(nsta_use .lt. 4) then
    close(unitnum)
    write(0, '(a)') "Number of stations for calculation, nsta_use, should be larger than 4"
    error stop
  endif

  !!read masterevent parameter
  open(newunit = unitnum, file = masterevent_param)
  nev_master = 0
  read(unitnum, *)
  do
    read(unitnum, *, iostat = ios)
    if(ios .ne. 0) exit
    nev_master = nev_master + 1
  enddo
  nev_master = nev_master / 2
  allocate(evloc_master(1 : nev_master), log_evamp_master_ratio(1 : nev_master))
  allocate(obsamp_master(1 : nsta, 1 : nev_master))
  rewind(unitnum)
  read(unitnum, *)
  mean_lon = 0.0_dp
  mean_lat = 0.0_dp
  mean_depth = 0.0_dp
  do j = 1, nev_master
    read(unitnum, *) evloc_master(j)%lon, evloc_master(j)%lat, evloc_master(j)%depth
    read(unitnum, *) (obsamp_master(i, j), i = 1, nsta)
    mean_lon = mean_lon + evloc_master(j)%lon
    mean_lat = mean_lat + evloc_master(j)%lat
    mean_depth = mean_depth + evloc_master(j)%depth
  enddo
  close(unitnum)
  mean_lon = mean_lon / real(nev_master, kind = dp)
  mean_lat = mean_lat / real(nev_master, kind = dp)
  mean_depth = mean_depth / real(nev_master, kind = dp)

  write(0, '(a, 3(f9.4, 1x))') "mean lon, lat, depth = ", mean_lon, mean_lat, mean_depth

  do i = 1, nev_master
    evloc_master(i)%xeast = (evloc_master(i)%lon - mean_lon) * deg2rad &
    &                     * (r_earth - mean_depth) * sin(pi * 0.5_dp - mean_lat * deg2rad)
    evloc_master(i)%ynorth = (evloc_master(i)%lat - mean_lat) * deg2rad * (r_earth - mean_depth)

    !!velocity and Qinv at master event location
    lon_index = int((evloc_master(i)%lon   - lon_str_w) / dlon_str) + 1
    lat_index = int((evloc_master(i)%lat   - lat_str_s) / dlat_str) + 1
    z_index   = int((evloc_master(i)%depth - z_str_min) / dz_str)   + 1
    xgrid(1) = lon_str_w + real(lon_index - 1, kind = dp) * dlon_str; xgrid(2) = xgrid(1) + dlon_str
    ygrid(1) = lat_str_s + real(lat_index - 1, kind = dp) * dlat_str; ygrid(2) = ygrid(1) + dlat_str
    zgrid(1) = z_str_min + real(z_index   - 1, kind = dp) * dz_str  ; zgrid(2) = zgrid(1) + dz_str
    val_3d(1 : 2, 1 : 2, 1 : 2) &
    &  = velocity(lon_index : lon_index + 1, lat_index : lat_index + 1, z_index : z_index + 1, wavetype)
    call linear_interpolation_3d(evloc_master(i)%lon, evloc_master(i)%lat, evloc_master(i)%depth, &
    &                            xgrid, ygrid, zgrid, val_3d, evloc_master(i)%vel)
    val_3d(1 : 2, 1 : 2, 1 : 2) &
    &  = qinv(lon_index : lon_index + 1, lat_index : lat_index + 1, z_index : z_index + 1, wavetype)
    call block_interpolation_3d(evloc_master(i)%lon, evloc_master(i)%lat, evloc_master(i)%depth, &
    &                           xgrid, ygrid, zgrid, val_3d, evloc_master(i)%qinv)
  enddo 

  allocate(evdist_master(1 : nev_master))
  open(newunit = unitnum, file = trim(masterevent_sourceampfile))
  read(unitnum, *)
  do i = 1, nev_master
    read(unitnum, *) evindex_tmp, log_masterevent_sourceamp
    log_evamp_master_ratio(evindex_tmp) = log_masterevent_sourceamp
  enddo
  close(unitnum)

#if defined (WIN) || defined (SAC)
  allocate(sampling(1 : nsta), npts(1 : nsta), begin(1 : nsta))

#if defined (WIN)
  allocate(st_winch(nsta), sampling_int(1 : nsta))
  !!read channel table
  call winch__read_tbl(trim(win_chfilename), chtbl)
  !!find chid from given stname(nsta) and cmpnm
  allocate(ikey(nsta))
  do i = 1, nsta
    call winch__st2chid(chtbl, stname(i), trim(cmpnm), st_winch(i), ikey(i))
    if(ikey(i) .eq. 0) then
      write(0, '(5(a, 1x))') "station/comp =", trim(stname(i)), trim(cmpnm), &
      &                      "does not exist in", trim(win_chfilename)
      error stop
    endif
    write(0, '(6a)') "station name = ", trim(stname(i)), " comp = ", trim(cmpnm), " chid = ", st_winch(i)
  enddo
  !!read all waveform data from win-formatted file
  call win__read_file(trim(win_filename), st_winch, sampling_int, nsec, tim, waveform_obs_int, npts_win)
  sampling(1 : nsta) = 1.0_dp / real(sampling_int(1 : nsta), kind = dp)
  npts(1 : nsta)     = sampling_int(1 : nsta) * nsec
  begin(1 : nsta)    = 0.0_dp
  !!convert waveform data from digitized value to physical value, remove offset
  allocate(waveform_obs(1 : maxval(npts), 1 : nsta))
  waveform_obs(1 : maxval(npts), 1 : nsta) = 0.0_dp
  do j = 1, nsta
    do i = 1, npts(j)
      waveform_obs(i, j) = real(waveform_obs_int(i, j), kind = dp) * chtbl(ikey(j))%conv * order
    enddo
  enddo
#elif defined (SAC)
  !!read waveform data from sac
  allocate(stime(1 : nsta))
  do i = 1, nsta
    sacfile = trim(sacfile_index) // "." // trim(stname(i)) // "." // trim(cmpnm) // "." // sacfile_extension
    call read_sachdr(sacfile, delta=sampling(i), npts=npts(i), begin=begin(i), t0=stime(i))
  enddo
  allocate(waveform_obs(maxval(npts), nsta))
  do i = 1, nsta
    sacfile = trim(sacfile_index) // "." // trim(stname(i)) // "." // trim(cmpnm) // "." // sacfile_extension
    call read_sacdata(sacfile, npts(i), waveform_obs(:, i))
    waveform_obs(1 : npts(i), i) = waveform_obs(1 : npts(i), i) * order
  enddo

#endif

#if defined (TESTDATA)
#else
  !!remove offset
  do j = 1, nsta
    amp_avg = 0.0_dp
    icount = 0
    do i = 1, int(rms_tw / sampling(j))
      amp_avg = amp_avg + waveform_obs(i, j)
      icount = icount + 1
    enddo
    amp_avg = amp_avg / real(icount, kind = dp)
    waveform_obs(1 : npts(j), j) = waveform_obs(1 : npts(j), j) - amp_avg
  enddo
  !!bandpass filter
  write(0, '(a)') "Applying bandpass filter"
  do j = 1, nsta
    call calc_bpf_order(fl, fh, fs, ap, as, real(sampling(j), kind = dp), m, n, c)
    allocate(h(4 * m))
    call calc_bpf_coef(fl, fh, real(sampling(j), kind = dp), m, n, h, c, gn)
    call tandem1(waveform_obs(:, j), waveform_obs(:, j), npts(j), h, m, 1)
    waveform_obs(1 : npts(j), j) = waveform_obs(1 : npts(j), j) * gn
    deallocate(h)
  enddo
#endif
#endif /* -DWIN || -DSAC */



  !!calculate ray length, pulse width, unit vector of ray incident
  write(0, '(a)') "calculate ray length, pulse width, and ray incident vector for master events"

  !!check whether the depth of master event location is lower than the topo
  do i = 1, nev_master
    lon_index = int((evloc_master(i)%lon - lon_topo(1)) / dlon_topo) + 1
    lat_index = int((evloc_master(i)%lat - lat_topo(1)) / dlat_topo) + 1
    xgrid(1 : 2) = [lon_topo(lon_index), lon_topo(lon_index + 1)]
    ygrid(1 : 2) = [lat_topo(lat_index), lat_topo(lat_index + 1)]
    val_2d(1 : 2, 1 : 2) = topography(lon_index : lon_index + 1, lat_index : lat_index + 1)
    call linear_interpolation_2d(evloc_master(i)%lon, evloc_master(i)%lat, xgrid, ygrid, val_2d, topography_interpolate)
    if(evloc_master(i)%depth .lt. topography_interpolate) then
      write(0, '(a, f5.2, a)') "Depth of master event ", evloc_master(i)%depth, " is higher than the altitude there."
      error stop
    endif
  enddo

  allocate(hypodist(1 : nsta, 1 : nev_master), ray_azinc(1 : 2, 1 : nsta, 1 : nev_master))
  
  !!calculate traveltime from each master event to each station        
  masterevent_loop: do kk = 1, nev_master
    station_loop: do jj = 1, nsta
      !!calculate azimuth and hypocentral distance
      call greatcircle_dist(evloc_master(kk)%lat, evloc_master(kk)%lon, stlat(jj), stlon(jj), &
      &                     distance  = epdist, &
      &                     azimuth   = ray_azinc(1, jj, kk), &
      &                     delta_out = epdelta)
      lon_index = int((stlon(jj) - lon_str_w) / dlon_str) + 1
      lat_index = int((stlat(jj) - lat_str_s) / dlat_str) + 1
      z_index   = int((stdp(jj)  - z_str_min) / dz_str)   + 1
      !print *, lon_sta(jj), lon_w + real(lon_index - 1) * dlon
      !print *, lat_sta(jj), lat_s + real(lat_index - 1) * dlat
      hypodist(jj, kk) = sqrt((r_earth - evloc_master(kk)%depth) ** 2 + (r_earth - stdp(jj)) ** 2 &
      &            - 2.0_dp * (r_earth - evloc_master(kk)%depth) *      (r_earth - stdp(jj)) * cos(epdelta))

#if defined (V_CONST)
      !!homogeneous structure: ray incident angle is calculated using cosine function (assuming cartesian coordinate)
      ray_azinc(2, jj, kk) = acos(epdist / hypodist(jj, kk)) + pi * 0.5_dp
#else
      !!do ray tracing with pseudobending scheme
      raypath_lon(1) = evloc_master(kk)%lon
      raypath_lat(1) = evloc_master(kk)%lat
      raypath_dep(1) = evloc_master(kk)%depth
      raypath_lon(nraypath_ini) = stlon(jj)
      raypath_lat(nraypath_ini) = stlat(jj)
      raypath_dep(nraypath_ini) = stdp(jj)
      do i = 2, nraypath_ini - 1
        raypath_lon(i) = raypath_lon(i - 1) + (raypath_lon(nraypath_ini) - raypath_lon(1)) / real(nraypath_ini, kind = dp)
        raypath_lat(i) = raypath_lat(i - 1) + (raypath_lat(nraypath_ini) - raypath_lat(1)) / real(nraypath_ini, kind = dp)
        raypath_dep(i) = raypath_dep(i - 1) + (raypath_dep(nraypath_ini) - raypath_dep(1)) / real(nraypath_ini, kind = dp)
      enddo
      nraypath = nraypath_ini
      call pseudobending3D(raypath_lon, raypath_lat, raypath_dep, nraypath, ndiv_raypath, &
      &                    velocity(:, :, :, wavetype), lon_str_w, lat_str_s, z_str_min, dlon_str, dlat_str, dz_str, &
      &                    ttime_tmp, ray_az = ray_azinc(1, jj, kk), ray_incangle = ray_azinc(2, jj, kk))

      !write(0, '(a, 4(f8.4, 1x))') "masterevent lon, lat, depth = ", &
      !&                             evloc_master(kk)%lon, evloc_master(kk)%lat, evloc_master(kk)%depth
      !write(0, '(a, 3(f8.4, 1x))') "station lon, lat, depth = ", stlon(jj), stlat(jj), stdp(jj)
      !write(0, '(a, 2(f8.4, 1x))') "ray azimuth and inc_angle (deg) = ", &
      !&                             ray_azinc(1, jj, kk) * rad2deg, ray_azinc(2, jj, kk) * rad2deg
      !write(0, '(a, f5.2)') "traveltime (s) = ", ttime(jj, kk)
#endif /* -DV_CONST or not */
    enddo station_loop
  enddo masterevent_loop

#if defined (WIN) || defined (SAC)
  !!make amplitude data from win- or sac-formatted waveform data
  !!count nsubevent
  nsubevent = 0
  ot_tmp = ot_begin
  count_loop: do
    if(ot_tmp + rms_tw .gt. ot_end) exit
    ot_tmp = ot_tmp + ot_shift
    nsubevent = nsubevent + 1
  enddo count_loop
  write(0, '(a, i0)') "nsubevent = ", nsubevent
  allocate(obsamp_sub(1 : nsta, 1 : nsubevent))
  do j = 1, nsta
    obsamp_noise(j) = 0.0_dp
    icount = 0
    do i = int(rms_tw / sampling(j)) + 1, int(rms_tw / sampling(j)) * 2 
      obsamp_noise(j) = obsamp_noise(j) + waveform_obs(i, j) ** 2
      icount = icount + 1
    enddo
    obsamp_noise(j) = sqrt(obsamp_noise(j) / real(icount, kind = dp))
  enddo
#else
  !!read amplitudes of subevents from text file
  open(newunit = unitnum, file = subevent_param)
  read(unitnum, *)
  read(unitnum, *) nsubevent
  write(0, '(a, i0)') "nsubevent = ", nsubevent
  allocate(obsamp_sub(1 : nsta, 1 : nsubevent))
  do j = 1, nsubevent
    read(unitnum, *) (obsamp_sub(i, j), i = 1, nsta)
  enddo
  close(unitnum)
  obsamp_noise(1 : nsta) = 0.0_dp
#endif /* -DWIN || -DSAC */


  allocate(evamp_sub(1 : nsubevent), evloc_sub(1 : nsubevent), log_sourceamp_tmp(1 : nev_master * nsta))
  !!Set up the observation vector and inversion matrix
  do k = 1, nsubevent

    write(0, '(a, i0)') "k = ", k
#if defined (WIN) || defined (SAC)
    ot_tmp = ot_begin + ot_shift * real(k - 1, kind = dp)
    write(0, '(a, f8.1)') "origin time = ", ot_tmp
#endif

    !!calculate observed amplitude
#if defined (WIN) || defined (SAC)
    do j = 1, nsta
      obsamp_sub(j, k) = 0.0_dp
      icount = 0
      do i = 1, int(rms_tw / sampling(j) + 0.5_dp)
        time_index = int((ot_tmp - begin(j))) + i
        if(time_index .ge. 1 .and. time_index .le. npts(j)) then
           obsamp_sub(j, k) = obsamp_sub(j, k) + waveform_obs(time_index, j) ** 2
           icount = icount + 1
         endif
      enddo
      obsamp_sub(j, k) = sqrt(obsamp_sub(j, k) / real(icount, kind = dp))
    enddo
#endif /* (-DWIN || -DSAC) or not */

    !!check sn ratio
    use_flag_tmp(1 : nsta) = .false.
    icount = 0
    do i = 1, nsta
      if(use_flag(i) .eqv. .false.) then
        use_flag_tmp(i) = .false.
        cycle
      else
        if(obsamp_sub(i, k) .gt. snratio_accept * obsamp_noise(i)) then
          use_flag_tmp(i) = .true.
          icount = icount + 1
        else
          use_flag_tmp(i) = .false.
        endif
      endif
    enddo
    if(icount .lt. nsta_use_minimum) cycle


    !!do particlefilter
    !!initialize particles
    do i = 1, nparticle
      call gen_random_number(randomnumber_status, rnd)
      particle_loc(i)%lon   = particle_lon_w + (particle_lon_e - particle_lon_w) * rnd
      particle_loc(i)%xeast = (particle_loc(i)%lon - mean_lon) * deg2rad &
      &                     * (r_earth - mean_depth) * sin(pi * 0.5_dp - mean_lat * deg2rad)
      call gen_random_number(randomnumber_status, rnd)
      particle_loc(i)%lat    = particle_lat_s + (particle_lat_n - particle_lat_s) * rnd
      particle_loc(i)%ynorth = (particle_loc(i)%lat - mean_lat) * deg2rad * (r_earth - mean_depth)
      call gen_random_number(randomnumber_status, rnd)
      particle_loc(i)%depth  = particle_depth_min + (particle_depth_max - particle_depth_min) * rnd
      !print *, i, particle_loc(i)%lon, particle_loc(i)%lat, particle_loc(i)%depth
    enddo

    particlefilter_search_count = 0
    iteration_count = 0
    particlefilter_search: do
      !!calculate likelihood of each particle
      kahan_val1 = 0.0_dp
      likelihood_sum_tmp = 0.0_dp
      iteration_count = iteration_count + 1
      particleloop: do kk = 1, nparticle
        !!calculate source amplitude for each particle, using median value among stations
        log_sourceamp_tmp(1 : nev_master * nsta) = real(-huge, kind = dp)
        do jj = 1, nev_master
          do ii = 1, nsta
            if(use_flag(ii) .eqv. .false.) cycle
            normal_vector(1 : 3) = [sin(ray_azinc(2, ii, jj)) * cos(ray_azinc(1, ii, jj)), &  !!latitude (ynorth)
            &                       sin(ray_azinc(2, ii, jj)) * sin(ray_azinc(1, ii, jj)), &  !!longitude (xeast)
            &                       cos(ray_azinc(2, ii, jj))]                                !!depth (down+)
            matrix_const = pi * freq * evloc_master(jj)%qinv / evloc_master(jj)%vel + 1.0_dp / hypodist(ii, jj)
            log_sourceamp_tmp(ii * (jj - 1) + ii) &
            &  = log(obsamp_sub(ii, k) / obsamp_master(ii, jj)) + log_evamp_master_ratio(jj) &
            &  + matrix_const * (normal_vector(2) * (particle_loc(kk)%xeast  - evloc_master(jj)%xeast) &
            &                  + normal_vector(1) * (particle_loc(kk)%ynorth - evloc_master(jj)%ynorth) &
            &                  + normal_vector(3) * (particle_loc(kk)%depth  - evloc_master(jj)%depth))
          enddo
        enddo
        call combsort(log_sourceamp_tmp)
        call pickup_medianval(log_sourceamp_tmp, log_sourceamp_particle(kk))

        !!likelihood function
        likelihood_particle(kk) = 0.0_dp
        do jj = 1, nev_master
          do ii = 1, nsta
            if(use_flag(ii) .eqv. .false.) cycle
            normal_vector(1 : 3) = [sin(ray_azinc(2, ii, jj)) * cos(ray_azinc(1, ii, jj)), &  !!latitude (ynorth)
            &                       sin(ray_azinc(2, ii, jj)) * sin(ray_azinc(1, ii, jj)), &  !!longitude (xeast)
            &                       cos(ray_azinc(2, ii, jj))]                              !!depth (down+)
            matrix_const = pi * freq * evloc_master(jj)%qinv / evloc_master(jj)%vel + 1.0_dp / hypodist(ii, jj)
            residual = log(obsamp_sub(ii, k) / obsamp_master(ii, jj)) &
            &        - (log_sourceamp_particle(kk) - log_evamp_master_ratio(jj) &
            &        - matrix_const * (normal_vector(2) * (particle_loc(kk)%xeast  - evloc_master(jj)%xeast) &
            &                        + normal_vector(1) * (particle_loc(kk)%ynorth - evloc_master(jj)%ynorth) &
            &                        + normal_vector(3) * (particle_loc(kk)%depth  - evloc_master(jj)%depth)))
            likelihood_tmp = likelihood_modified(residual, stddev_amp, likelihood_weight(c0, c1, k0))
            !likelihood_tmp = exp(-(residual ** 2) / (2.0_dp * stddev_amp ** 2))
            likelihood_particle(kk) = likelihood_renew(likelihood_particle(kk), likelihood_tmp)
            !print '(i0, 1x, (6(e15.7, 1x)))', &
            !&  ii, particle_loc(kk)%lon, particle_loc(kk)%lat, log_sourceamp_particle(kk), residual, likelihood_tmp, &
            !&  likelihood_particle(kk)
          enddo
        enddo
             
        kahan_val2 = likelihood_sum_tmp + likelihood_particle(kk)
        if(abs(likelihood_sum_tmp) .ge. abs(likelihood_particle(kk))) then
          kahan_val1 = kahan_val1 + (likelihood_sum_tmp - kahan_val2) + likelihood_particle(kk)
        else
          kahan_val1 = kahan_val1 + (likelihood_particle(kk) - kahan_val2) + likelihood_sum_tmp
        endif
        likelihood_sum_tmp = kahan_val2
      enddo particleloop
      likelihood_sum_tmp = likelihood_sum_tmp + kahan_val1
 
      max_likelihood_loc = maxloc(likelihood_particle)
      print *, iteration_count, particle_loc(max_likelihood_loc(1))%lon, particle_loc(max_likelihood_loc(1))%lat, &
      &        particle_loc(max_likelihood_loc(1))%depth

      if(likelihood_sum_tmp .le. 1.0e-38_dp) error stop
      normalize_likelihood = 1.0_dp / likelihood_sum_tmp

      !!Condition for exit particlefilter_search loop
      if(maxval(likelihood_particle) .le. maxval_likelihood_particle) then
        particlefilter_search_count = particlefilter_search_count + 1
      else
        maxval_likelihood_particle = maxval(likelihood_particle)
      endif
      if(particlefilter_search_count .ge. niteration) exit particlefilter_search
      if(iteration_count .ge. iteration_count_max)    exit particlefilter_search

      !!redistribute particle
      particle_probability(1) = likelihood_particle(1) * normalize_likelihood
      do ii = 2, nparticle
        particle_probability(ii) = particle_probability(ii - 1) + likelihood_particle(ii) * normalize_likelihood
      enddo
      do jj = 1, nparticle
        call gen_random_number(randomnumber_status, rnd)
        do ii = 1, nparticle
          if(rnd .le. particle_probability(ii)) exit
        enddo
        if(ii .gt. nparticle) ii = nparticle
        call gen_random_number(randomnumber_status, rnd1)
        call gen_random_number(randomnumber_status, rnd2)
        rnd = sqrt(-2.0_dp * log(rnd1)) * cos(2.0_dp * pi * rnd2)
        particle_newloc(jj)%lon = particle_loc(ii)%lon + rnd * stddev_lonlat
        rnd = sqrt(-2.0_dp * log(rnd1)) * sin(2.0_dp * pi * rnd2)
        particle_newloc(jj)%lat = particle_loc(ii)%lat + rnd * stddev_lonlat
        call gen_random_number(randomnumber_status, rnd1)
        call gen_random_number(randomnumber_status, rnd2)
        rnd = sqrt(-2.0_dp * log(rnd1)) * cos(2.0_dp * pi * rnd2)
        particle_newloc(jj)%depth = particle_loc(ii)%depth + rnd * stddev_depth
      enddo       

      particle_loc(1 : nparticle) = particle_newloc(1 : nparticle)
      do jj = 1, nparticle
        particle_loc(jj)%xeast = (particle_loc(jj)%lon - mean_lon) * deg2rad &
        &                      * (r_earth - mean_depth) * sin(pi * 0.5_dp - mean_lat * deg2rad)
        particle_loc(jj)%ynorth = (particle_loc(jj)%lat - mean_lat) * deg2rad * (r_earth - mean_depth)
      enddo
    enddo particlefilter_search

    !!location
    max_likelihood_loc = maxloc(likelihood_particle)
    evloc_sub(k) = particle_loc(max_likelihood_loc(1))
    evamp_sub(k) = exp(log_sourceamp_particle(max_likelihood_loc(1)))

    !!error
    stderr_logamp = 0.0_dp
    stderr_lon = 0.0_dp
    stderr_lat = 0.0_dp
    stderr_depth = 0.0_dp
    do ii = 1, nparticle
      stderr_logamp = stderr_logamp &
      &  + likelihood_particle(ii) * normalize_likelihood * (log(evamp_sub(k)) - log_sourceamp_particle(ii)) ** 2
      stderr_lon = stderr_lon &
      &  + likelihood_particle(ii) * normalize_likelihood * (evloc_sub(k)%lon - particle_loc(ii)%lon) ** 2
      stderr_lat = stderr_lat &
      &  + likelihood_particle(ii) * normalize_likelihood * (evloc_sub(k)%lat - particle_loc(ii)%lat) ** 2
      stderr_depth = stderr_depth &
      &  + likelihood_particle(ii) * normalize_likelihood * (evloc_sub(k)%depth - particle_loc(ii)%depth) ** 2
    enddo
 
    
    call int_to_char(k, len(cindex), cindex)
    particle_outfile = "particle_" // cindex // ".txt"
    open(newunit = outunit, file = trim(particle_outfile))
    do ii = 1, nparticle
      write(outunit, *) particle_loc(ii)%lon, particle_loc(ii)%lat, particle_loc(ii)%depth, &
      &                 likelihood_particle(ii) * normalize_likelihood
    enddo
    close(outunit)


  enddo        !!nsubevent

  !!output result
  stop
end program AmplitudeSourceLocation_multimasterevent_pf

