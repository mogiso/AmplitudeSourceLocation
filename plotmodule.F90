module plotvariables
  use nrtype
  implicit none

   integer,         parameter :: iwin_map = 0
   real(kind = sp), parameter :: window_width = 250.0_sp, window_height = 250.0_sp, scale = 1.0_sp
   real(kind = sp), parameter :: window_x = 0.0_sp, window_y = -250.0_sp
   real(kind = sp), parameter :: map_width = 200.0_sp, map_height = 200.0_sp, slice_height = 4.0_sp
   real(kind = sp), parameter :: origin_map(1 : 2) = [10.0_sp, 60.0_sp], origin_londepth(1 : 2) = [10.0_sp, 10.0_sp], &
   &                             origin_depthlat(1 : 2) = [210.0_sp, 60.0_sp]
   real(kind = fp), parameter :: center_lon = 144.1_fp, center_lat = 43.38_fp, &
   &                             maplon_w = 143.96_fp, maplon_e = 144.06_fp, maplat_s = 43.34_fp, maplat_n = 43.42_fp, &
   &                             slice_depth_min = -1.5_fp, slice_depth_max = 2.0_fp

  !!Color palette
  integer,            public, parameter :: color_likelihood(1 : 3, 1 : 10) = reshape([255, 255, 204, &  !!scm/lajolla -T0/8/1
  &                                                                                   253, 245, 175, &
  &                                                                                   247, 216, 117, &
  &                                                                                   237, 174,  86, &
  &                                                                                   229, 136,  81, &
  &                                                                                   208,  96,  76, &
  &                                                                                   155,  68,  63, &
  &                                                                                    99,  51,  40, &
  &                                                                                    48,  34,  16, &
  &                                                                                    26,  26,   1], [3, 10])

end module plotvariables

module plotmodule
  private
  public :: plot_particle, plot_particle_maxlikelihood, plot_slowness_vector, read_coastline, plot_coastline, &
  &         plot_currentdate, plot_legend, epicenter2char, plot_eplist, plot_init, plot_end, plot_clear

  contains

  subroutine plot_init(iwin, title)
    use nrtype
    use plotvariables
    implicit none
    integer, intent(in) :: iwin
    character(len = *), intent(in) :: title

    call pc_plotinit(iwin, trim(title), window_x, window_y, window_width, window_height, scale)
    return
  end subroutine plot_init

  subroutine plot_clear(iwin)
    use nrtype
    implicit none
    integer, intent(in) :: iwin

    call pc_clear(iwin)
    return
  end subroutine plot_clear

  subroutine plot_end(iwin)
    use nrtype
    implicit none
    integer, intent(in) :: iwin

    call pc_plotend(iwin, 1)
    return
  end subroutine plot_end

  subroutine plot_flush(iwin)
    implicit none
    integer, intent(in) :: iwin
    call pc_flush(iwin)
    return
  end subroutine plot_flush


  subroutine plot_particle(iwin_plot, particle_loc, likelihood_particle)
    use nrtype, only : fp, sp
    use mapprojection
    use def_structure
    use plotvariables
    implicit none
    integer, intent(in)         :: iwin_plot
    real(kind = fp), intent(in) :: likelihood_particle(:)
    type(location),  intent(in) :: particle_loc(:)
    real(kind = fp) :: map_x, map_y, likelihood_tmp, maprange_x(1 : 2), maprange_y(1 : 2), &
    &                  dwidth, dheight, ddepth
    real(kind = sp) :: plot_x, plot_y, plot_z
    integer :: i, colorindex, maxloc_likelihood(1), nparticle

    call mercator(center_lon, maplon_w, maplat_s, maprange_x(1), maprange_y(1))
    call mercator(center_lon, maplon_e, maplat_n, maprange_x(2), maprange_y(2))
    dwidth  = 1.0_fp / (maprange_x(2) - maprange_x(1))
    dheight = 1.0_fp / (maprange_y(2) - maprange_y(1))
    ddepth  = 1.0_fp / (slice_depth_max - slice_depth_min)

    nparticle = ubound(particle_loc, 1)

    call pc_setline(iwin_plot, 1)

    do i = 1, nparticle
      if(mod(i, 8) .ne. 0) cycle
      call mercator(center_lon, particle_loc(i)%lon, particle_loc(i)%lat, map_x, map_y)
      plot_x  = real((map_x  - maprange_x(1)) * dwidth,  kind = sp) * map_width  + origin_map(1)
      plot_y  = real((map_y  - maprange_y(1)) * dheight, kind = sp) * map_height + origin_map(2)
      plot_z  = real((particle_loc(i)%depth - slice_depth_min) * ddepth, kind = sp) * slice_height
      if(.not. (plot_x .gt. 0.0_sp .and. plot_x .lt. map_width)) cycle
      if(.not. (plot_y .gt. 0.0_sp .and. plot_y .lt. map_height)) cycle
      likelihood_tmp = likelihood_particle(i)
      if(likelihood_tmp .le. 0.1_fp) then
        colorindex = 1
      elseif(likelihood_tmp .gt. 0.1_fp .and. likelihood_tmp .le. 0.2_fp) then
        colorindex = 2
      elseif(likelihood_tmp .gt. 0.2_fp .and. likelihood_tmp .le. 0.5_fp) then
        colorindex = 3
      elseif(likelihood_tmp .gt. 0.5_fp .and. likelihood_tmp .le. 1.0_fp) then
        colorindex = 4
      elseif(likelihood_tmp .gt. 1.0_fp .and. likelihood_tmp .le. 2.0_fp) then
        colorindex = 5
      elseif(likelihood_tmp .gt. 2.0_fp .and. likelihood_tmp .le. 5.0_fp) then
        colorindex = 6
      elseif(likelihood_tmp .gt. 5.0_fp .and. likelihood_tmp .le. 10.0_fp) then
        colorindex = 7
      elseif(likelihood_tmp .gt. 10.0_fp .and. likelihood_tmp .le. 20.0_fp) then
        colorindex = 8
      elseif(likelihood_tmp .gt. 20.0_fp .and. likelihood_tmp .le. 50.0_fp) then
        colorindex = 9
      elseif(likelihood_tmp .gt. 50.0_fp) then
        colorindex = 10
      endif
      call pc_setcolor(iwin_plot, &
      &                color_likelihood(1, colorindex), color_likelihood(2, colorindex), color_likelihood(3, colorindex))
      call pc_symbol(iwin_plot, plot_x, plot_y, 3.0_sp, 1, 0)
      call pc_setcolor(iwin_plot, 0, 0, 0)
      call pc_symbol(iwin_plot, plot_x, plot_y, 3.0_sp, 1, 1)
    enddo
    maxloc_likelihood = maxloc(likelihood_particle)
    call mercator(center_lon, particle_loc(maxloc_likelihood(1))%lon, particle_loc(maxloc_likelihood(1))%lat, map_x, map_y)
    plot_x  = real((map_x - maprange_x(1)) * dwidth,  kind = sp) * map_width  + origin_map(1)
    plot_y  = real((map_y - maprange_y(1)) * dheight, kind = sp) * map_height + origin_map(2)
    if((plot_x .gt. 0.0_sp .and. plot_x .lt. map_width) .and. (plot_y .gt. 0.0_sp .and. plot_y .lt. map_height)) then 
      call pc_symbol(iwin_map, plot_x, plot_y, 8.0_sp, 1, 0)
      call pc_setcolor(iwin_map, 255, 255, 255)
      call pc_symbol(iwin_map, plot_x, plot_y, 3.5_sp, 1, 0)
    endif

    write(0, '(a, f0.4, a, f0.4, a, e15.7)') " Lon = ", particle_loc(maxloc_likelihood(1))%lon, &
    &                                        " Lat = ", particle_loc(maxloc_likelihood(1))%lat, &
    &                                        " likelihood = ", likelihood_particle(maxloc_likelihood(1))

    return
  end subroutine plot_particle

  subroutine plot_particle_maxlikelihood(iwin_plot, particle_loc, likelihood_particle)
    use nrtype, only : fp, sp
    use mapprojection
    use def_structure
    use plotvariables
    implicit none
    integer,         intent(in) :: iwin_plot
    real(kind = fp), intent(in) :: likelihood_particle(:)
    type(location),  intent(in) :: particle_loc(:)
    real(kind = fp) :: map_x, map_y, dwidth, dheight, ddepth, maprange_x(1 : 2), maprange_y(1 : 2)
    real(kind = sp) :: plot_x, plot_y
    integer :: maxloc_likelihood(1)

    call mercator(center_lon, maplon_w, maplat_s, maprange_x(1), maprange_y(1))
    call mercator(center_lon, maplon_e, maplat_n, maprange_x(2), maprange_y(2))
    dwidth  = 1.0_fp / (maprange_x(2) - maprange_x(1))
    dheight = 1.0_fp / (maprange_y(2) - maprange_y(1))
    ddepth  = 1.0_fp / (slice_depth_max - slice_depth_min)

    maxloc_likelihood = maxloc(likelihood_particle)
    call mercator(center_lon, particle_loc(maxloc_likelihood(1))%lon, particle_loc(maxloc_likelihood(1))%lat, map_x, map_y)
    plot_x  = real((map_x  - maprange_x(1)) * dwidth,  kind = sp) * map_width  + origin_map(1)
    plot_y  = real((map_y  - maprange_y(1)) * dheight, kind = sp) * map_height + origin_map(2)
    call pc_setcolor(iwin_map, 0, 0, 0)
    !call pc_setline(iwin_map, 9)
    call pc_symbol(iwin_plot, plot_x, plot_y, 8.0_sp, 1, 0)
    call pc_setcolor(iwin_plot, 255, 255, 255)
    call pc_symbol(iwin_plot, plot_x, plot_y, 3.5_sp, 1, 0)

    write(0, '(a, f0.4, a, f0.4, a, e15.7)') " Lon = ", particle_loc(maxloc_likelihood(1))%lon, &
    &                                        " Lat = ", particle_loc(maxloc_likelihood(1))%lat, &
    &                                        " likelihood = ", likelihood_particle(maxloc_likelihood(1))

    return
  end subroutine plot_particle_maxlikelihood

  subroutine read_coastline(coastline_txt, mapbuf)
    implicit none
    character(len = *),              intent(in)  :: coastline_txt
    character(len = *), allocatable, intent(out) :: mapbuf(:)
    character(len = 255)                         :: mapbuf_tmp
    integer :: i, ncoastline, ios, unitnum
    
    ncoastline = 0
    open(newunit = unitnum, file = trim(coastline_txt))
    do
      read(unitnum, '(a255)', iostat = ios) mapbuf_tmp
      if(ios .ne. 0) exit
      if(mapbuf_tmp(1 : 1) .eq. "#") cycle
      ncoastline = ncoastline + 1
    enddo
    rewind(unitnum)
    allocate(mapbuf(1 : ncoastline))
    i = 1
    do
      read(unitnum, '(a255)', iostat = ios) mapbuf
      if(ios .ne. 0) exit
      if(mapbuf_tmp(1 : 1) .eq. "#") cycle
      mapbuf(i) = mapbuf_tmp
      i = i + 1
    enddo
    close(unitnum)
    return
  end subroutine read_coastline

  subroutine plot_coastline(iwin_plot, mapbuf)
    use nrtype, only : fp, sp
    use mapprojection
    use plotvariables
    implicit none

    integer,            intent(in) :: iwin_plot
    character(len = *), intent(in) :: mapbuf(:)
    integer                        :: i, mapcount, ncoastline
    real(kind = fp)                :: map_x, map_y, map_x1, map_y1, maplon, maplat, dwidth, dheight, &
    &                                 maprange_x(1 : 2), maprange_y(1 : 2)
    real(kind = sp)                :: plot_x, plot_x1, plot_y, plot_y1

    ncoastline = ubound(mapbuf, 1)
    call mercator(center_lon, maplon_w, maplat_s, maprange_x(1), maprange_y(1))
    call mercator(center_lon, maplon_e, maplat_n, maprange_x(2), maprange_y(2))
    dwidth = 1.0_fp / (maprange_x(2) - maprange_x(1))
    dheight = 1.0_fp / (maprange_y(2) - maprange_y(1))

    mapcount = 0
    call pc_setcolor(iwin_plot, 0, 0, 0)
    do i = 1, ncoastline
      if(mapbuf(i)(1 : 1) .eq. ">") then
        mapcount = 0
        cycle
      endif
      read(mapbuf(i), *) maplon, maplat
      call mercator(center_lon, maplon, maplat, map_x, map_y)
    
      if(mapcount .eq. 0) then
        mapcount = 1
        map_x1 = map_x
        map_y1 = map_y
        cycle
      endif
      plot_x  = real((map_x  - maprange_x(1)) * dwidth,  kind = sp) * map_width  + origin_map(1)
      plot_x1 = real((map_x1 - maprange_x(1)) * dwidth,  kind = sp) * map_width  + origin_map(1)
      plot_y  = real((map_y  - maprange_y(1)) * dheight, kind = sp) * map_height + origin_map(2)
      plot_y1 = real((map_y1 - maprange_y(1)) * dheight, kind = sp) * map_height + origin_map(2)
      map_x1 = map_x
      map_y1 = map_y
      call pc_line(iwin_plot, plot_x, plot_y, plot_x1, plot_y1)
    enddo

    plot_x  = real((maprange_x(1) - maprange_x(1)) * dwidth,  kind = sp) * map_width  + origin_map(1)
    plot_y  = real((maprange_y(1) - maprange_y(1)) * dheight, kind = sp) * map_height + origin_map(2)
    plot_x1 = real((maprange_x(1) - maprange_x(1)) * dwidth,  kind = sp) * map_width  + origin_map(1)
    plot_y1 = real((maprange_y(2) - maprange_y(1)) * dheight, kind = sp) * map_height + origin_map(2)
    call pc_line(iwin_plot, plot_x, plot_y, plot_x1, plot_y1)
    plot_x  = real((maprange_x(2) - maprange_x(1)) * dwidth,  kind = sp) * map_width  + origin_map(1)
    plot_y  = real((maprange_y(2) - maprange_y(1)) * dheight, kind = sp) * map_height + origin_map(2)
    call pc_line(iwin_plot, plot_x, plot_y, plot_x1, plot_y1)
    plot_x1 = real((maprange_x(1) - maprange_x(1)) * dwidth,  kind = sp) * map_width  + origin_map(1)
    plot_y1 = real((maprange_y(2) - maprange_y(1)) * dheight, kind = sp) * map_height + origin_map(2)
    call pc_line(iwin_plot, plot_x, plot_y, plot_x1, plot_y1)
    plot_x  = real((maprange_x(1) - maprange_x(1)) * dwidth,  kind = sp) * map_width  + origin_map(1)
    plot_y  = real((maprange_y(1) - maprange_y(1)) * dheight, kind = sp) * map_height + origin_map(2)
    call pc_line(iwin_plot, plot_x, plot_y, plot_x1, plot_y1)

  end subroutine plot_coastline

!  subroutine plot_currentdate(iwin_plot, yr, mo, dy, hh, mm, ss, width_tmp, height_tmp, dwidth, dheight)
!    use nrtype, only : sp, fp
!    use mapprojection
!    use plotvariables
!    implicit none
!    integer,            intent(in) :: iwin_plot
!    character(len = 2), intent(in) :: yr, mo, dy, hh, mm, ss
!    real(kind = fp),    intent(in) :: width_tmp(1 : 2), height_tmp(1 : 2), dwidth, dheight
!    real(kind = sp)                :: plot_x, plot_y
!    real(kind = fp)                :: map_x, map_y
!    character(len = 19)            :: date_txt
!
!    date_txt = "20" // yr // "/" // mo // "/" // dy // " " // hh // ":" // mm // ":" // ss
!    call mercator(center_lon, lon_w, lat_n, map_x, map_y)
!    plot_x  = real((map_x  - width_tmp(1))  * dwidth,  kind = sp) * map_width
!    plot_y  = real((map_y  - height_tmp(1)) * dheight, kind = sp) * map_height
!    call pc_rect(iwin_plot, plot_x, plot_y - 10.0_sp, plot_x + 80.0_sp, plot_y - 10.0_sp)
!    call pc_setcolor(iwin_plot, 255, 255, 255)
!    call pc_text(iwin_plot, plot_x, plot_y, 7.0, date_txt, 0.0, len(date_txt), 7)
!
!    return
!  end subroutine plot_currentdate
 

  subroutine plot_legend(iwin_plot)
    use nrtype, only : sp
    use plotvariables

    implicit none
    integer, intent(in) :: iwin_plot
    integer             :: i
    real(kind = sp)     :: plot_x, plot_y, vector_len
    character(len = 6)  :: plottext

    do i = 1, 10 
      if(i .eq. 1) then
        plottext = "0.1"
      elseif(i .eq. 2) then
        plottext = "0.2"
      elseif(i .eq. 3) then
        plottext = "0.5"
      elseif(i .eq. 4) then
        plottext = "1.0"
      elseif(i .eq. 5) then
        plottext = "2.0"
      elseif(i .eq. 6) then
        plottext = "5.0"
      elseif(i .eq. 7) then
        plottext = "10.0"
      elseif(i .eq. 8) then
        plottext = "20.0"
      elseif(i .eq. 9) then
        plottext = "50.0"
      elseif(i .eq. 10) then
        plottext = "5.0"
      endif
      plot_x = real(i, kind = sp) * 14.0_sp - 8.0_sp
      plot_y = 5.0_sp
      call pc_setline(iwin_plot, 1)
      call pc_setcolor(iwin_plot, color_likelihood(1, i), color_likelihood(2, i), color_likelihood(3, i))
      call pc_symbol(iwin_plot, plot_x, plot_y, 3.0_sp, 1, 0)
      call pc_setcolor(iwin_plot, 0, 0, 0)
      call pc_symbol(iwin_plot, plot_x, plot_y, 3.0_sp, 1, 1)
      plot_x = plot_x + 7.0_sp
      if(i .ne. 10) call pc_text(iwin_plot, plot_x, plot_y, 4.0, trim(plottext), 0.0, len(trim(plottext)), 5) 
    enddo
    plot_x = plot_x + 3.0_sp
    !call pc_text(iwin_plot, plot_x, plot_y, 4.0, trim(likelihood_legend_normalize_c), 0.0, &
    !&            len(trim(likelihood_legend_normalize_c)), 5) 
    call pc_flush(iwin_plot)

    return
  end subroutine plot_legend

!  subroutine plot_eplist(iwin_plot, epicenter_info, plot_x, plot_y)
!    use nrtype, only : sp
!    implicit none
!
!    integer,            intent(in) :: iwin_plot
!    character(len = *), intent(in) :: epicenter_info
!    real(kind = sp), intent(inout) :: plot_x, plot_y
!
!    call pc_text(iwin_plot, plot_x, plot_y, 6.0, trim(epicenter_info), 0.0, len(trim(epicenter_info)), 7)
!    plot_y = plot_y - plot_dy_eplist
! 
!    return
! end subroutine plot_eplist    

end module plotmodule
