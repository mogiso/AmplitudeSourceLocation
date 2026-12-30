module plotvariables
  use nrtype
  implicit none

   integer,         parameter :: iwin_map = 0
   real(kind = sp), parameter :: window_width = 250.0_sp, window_height = 250.0_sp, scale = 1.0_sp
   real(kind = sp), parameter :: window_x = 0.0_sp, window_y = -250.0_sp
   real(kind = sp), parameter :: map_width = 200.0_sp, map_height = 200.0_sp, slice_height = 4.0_sp
   real(kind = fp), parameter :: origin_map(1 : 2) = [1.0_fp, 6.0_fp], origin_londepth(1 : 2) = [1.0_fp, 1.0_fp], &
   &                             origin_depthlat(1 : 2) = [210.0_fp, 6.0_fp]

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


module plotmodule
  private
  public :: plot_particle, plot_particle_maxlikelihood, plot_slowness_vector, read_coastline, plot_coastline, &
  &         plot_currentdate, plot_legend, epicenter2char, plot_eplist, plot_init, plot_end

  contains

  subroutine plot_init(iwin, title)
    use nrtype
    implicit none
    integer, intent(in) :: iwin
    character(len = *), intent(in) :: title

    call pc_plotinit(iwin, trim(title), window_x, window_y, window_width, window_height, scale)
    return
  end subroutine plot_init

  subroutine plot_end(iwin)
    use nrtype
    implicit none
    integer, intent(in) :: iwin

    call pc_plotend(iwin, 1)
    return
  end subroutine plot_init



  subroutine plot_particle(iwin_plot, particle_loc, likelihood_particle, &
  &                        maplon_w, maplon_e, maplat_s, maplat_n, slice_depth_min, slice_depth_max, &
  &                        origin_map, origin_londepth, origin_depthlat)
    use nrtype, only : fp, sp
    use mapprojection
    use def_structure
    implicit none
    integer, intent(in)         :: iwin_plot
    real(kind = fp), intent(in) :: likelihood_particle(:), &
    &                              maplon_w, maplon_e, maplat_s, maplat_n, slice_depth_min, slice_depth_max, &
    &                              origin_map(1 : 2), origin_londepth(1 : 2), origin_depthlat(1 : 2)
    type(location),  intent(in) :: particle_loc(:)
    real(kind = fp) :: map_x, map_y, likelihood_tmp, maprange_x(1 : 2), maprange_y(1 : 2), &
    &                  dwidth, dheight, ddepth
    real(kind = sp) :: plot_x, plot_y, plot_z
    integer :: i, colorindex, maxloc_likelihood(1), nparticle

    call mercator(center_lon, maplon_w, maplat_s, maprange_x(1), maprange_y(1))
    call mercator(center_lon, maplon_e, maplat_n, maprange_x(2), maprange_y(2))
    dwidth = 1.0_fp / (maprange_x(2) - maprange_x(1))
    dheight = 1.0_fp / (maprange_y(2) - maprange_y(1))
    ddepth = 1.0_fp / (slice_depth_max - slice_depth_min)

    nparticle = ubound(particle_loc)

    call pc_setline(iwin_plot, 1)

    do i = 1, nparticle
      if(mod(i, 8) .ne. 0) cycle
      call mercator(center_lon, lon_particle(i), lat_particle(i), map_x, map_y)
      plot_x  = real((map_x  - width_tmp(1))  * dwidth,  kind = sp) * width 
      plot_y  = real((map_y  - height_tmp(1)) * dheight, kind = sp) * height
      plot_z  = real((
      if(.not. (plot_x .gt. 0.0_sp .and. plot_x .lt. width)) cycle
      if(.not. (plot_y .gt. 0.0_sp .and. plot_y .lt. height)) cycle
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
    call mercator(center_lon, lon_particle(maxloc_likelihood(1)), lat_particle(maxloc_likelihood(1)), map_x, map_y)
    plot_x  = real((map_x  - width_tmp(1))  * dwidth,  kind = sp) * width
    plot_y  = real((map_y  - height_tmp(1)) * dheight, kind = sp) * height
    if((plot_x .gt. 0.0_sp .and. plot_x .lt. width) .and. (plot_y .gt. 0.0_sp .and. plot_y .lt. height)) then 
      call pc_symbol(iwin_map, plot_x, plot_y, 8.0_sp, 1, 0)
      call pc_setcolor(iwin_map, 255, 255, 255)
      call pc_symbol(iwin_map, plot_x, plot_y, 3.5_sp, 1, 0)
    endif

    write(0, '(a, f0.4, a, f0.4, a, e15.7)') " Lon = ", lon_particle(maxloc_likelihood(1)), &
    &                                        " Lat = ", lat_particle(maxloc_likelihood(1)), &
    &                                        " likelihood = ", likelihood_particle(maxloc_likelihood(1))

    return
  end subroutine plot_particle

  subroutine plot_particle_maxlikelihood(iwin_plot, lon_particle, lat_particle, likelihood_particle, &
  &                                      width_tmp, height_tmp, dwidth, dheight)
    use nrtype, only : fp, sp
    use mapprojection
    implicit none
    integer,         intent(in) :: iwin_plot
    real(kind = fp), intent(in) :: lon_particle(:), lat_particle(:), likelihood_particle(:), &
    &                              width_tmp(1 : 2), height_tmp(1 : 2), dwidth, dheight
    real(kind = fp) :: map_x, map_y
    real(kind = sp) :: plot_x, plot_y
    integer :: maxloc_likelihood(1)

    maxloc_likelihood = maxloc(likelihood_particle)
    call mercator(center_lon, lon_particle(maxloc_likelihood(1)), lat_particle(maxloc_likelihood(1)), map_x, map_y)
    plot_x  = real((map_x  - width_tmp(1))  * dwidth,  kind = sp) * width
    plot_y  = real((map_y  - height_tmp(1)) * dheight, kind = sp) * height
    call pc_setcolor(iwin_map, 0, 0, 0)
    !call pc_setline(iwin_map, 9)
    call pc_symbol(iwin_plot, plot_x, plot_y, 8.0_sp, 1, 0)
    call pc_setcolor(iwin_plot, 255, 255, 255)
    call pc_symbol(iwin_plot, plot_x, plot_y, 3.5_sp, 1, 0)

    write(0, '(a, f0.4, a, f0.4, a, e15.7)') " Lon = ", lon_particle(maxloc_likelihood(1)), &
    &                                        " Lat = ", lat_particle(maxloc_likelihood(1)), &
    &                                        " likelihood = ", likelihood_particle(maxloc_likelihood(1))

  end subroutine plot_particle_maxlikelihood

  subroutine read_coastline(coastline_txt, mapbuf)
    implicit none
    character(len = *),              intent(in)  :: coastline_txt
    character(len = *), allocatable, intent(out) :: mapbuf(:)
    character(len = 255)                         :: mapbuf_tmp
    integer :: i, ncoastline, ios
    
    ncoastline = 0
    open(unit = 10, file = trim(coastline_txt))
    do
      read(10, '(a255)', iostat = ios) mapbuf_tmp
      if(ios .ne. 0) exit
      if(mapbuf_tmp(1 : 1) .eq. "#") cycle
      ncoastline = ncoastline + 1
    enddo
    rewind(10)
    allocate(mapbuf(1 : ncoastline))
    i = 1
    do
      read(10, '(a255)', iostat = ios) mapbuf
      if(ios .ne. 0) exit
      if(mapbuf_tmp(1 : 1) .eq. "#") cycle
      mapbuf(i) = mapbuf_tmp
      i = i + 1
    enddo
    close(10)
    return
  end subroutine read_coastline

  subroutine plot_coastline(iwin_plot, ncoastline, mapbuf, width_tmp, height_tmp, dwidth, dheight)
    use nrtype, only : fp, sp
    use mapprojection
    implicit none

    real(kind = fp),    intent(in) :: width_tmp(1 : 2), height_tmp(1 : 2), dwidth, dheight
    integer,            intent(in) :: iwin_plot, ncoastline
    character(len = *), intent(in) :: mapbuf(1 : ncoastline)
    integer                        :: i, mapcount
    real(kind = fp)                :: map_x, map_y, map_x1, map_y1, maplon, maplat
    real(kind = sp)                :: plot_x, plot_x1, plot_y, plot_y1

    mapcount = 0
    call pc_setcolor(iwin_map, 0, 0, 0)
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
      plot_x  = real((map_x  - width_tmp(1))  * dwidth,  kind = sp) * width
      plot_x1 = real((map_x1 - width_tmp(1))  * dwidth,  kind = sp) * width
      plot_y  = real((map_y  - height_tmp(1)) * dheight, kind = sp) * height
      plot_y1 = real((map_y1 - height_tmp(1)) * dheight, kind = sp) * height
      map_x1 = map_x
      map_y1 = map_y
      call pc_line(iwin_plot, plot_x, plot_y, plot_x1, plot_y1)
    enddo
  end subroutine plot_coastline

  subroutine plot_currentdate(iwin_plot, yr, mo, dy, hh, mm, ss, width_tmp, height_tmp, dwidth, dheight)
    use nrtype, only : sp, fp
    use mapprojection
    implicit none
    integer,            intent(in) :: iwin_plot
    character(len = 2), intent(in) :: yr, mo, dy, hh, mm, ss
    real(kind = fp),    intent(in) :: width_tmp(1 : 2), height_tmp(1 : 2), dwidth, dheight
    real(kind = sp)                :: plot_x, plot_y
    real(kind = fp)                :: map_x, map_y
    character(len = 19)            :: date_txt

    date_txt = "20" // yr // "/" // mo // "/" // dy // " " // hh // ":" // mm // ":" // ss
    call mercator(center_lon, lon_w, lat_n, map_x, map_y)
    plot_x  = real((map_x  - width_tmp(1))  * dwidth,  kind = sp) * width
    plot_y  = real((map_y  - height_tmp(1)) * dheight, kind = sp) * height
    call pc_rect(iwin_plot, plot_x, plot_y - 10.0_sp, plot_x + 80.0_sp, plot_y - 10.0_sp)
    call pc_setcolor(iwin_plot, 255, 255, 255)
    call pc_text(iwin_plot, plot_x, plot_y, 7.0, date_txt, 0.0, len(date_txt), 7)

    return
  end subroutine plot_currentdate
 

  subroutine plot_legend(iwin_plot)
    use nrtype, only : sp

    implicit none
    integer, intent(in) :: iwin_plot
    integer             :: i
    real(kind = sp)     :: plot_x, plot_y, vector_len
    character(len = 6)  :: plottext

    call pc_setbkcolor(iwin_legend, 255, 255, 255)
    vector_len = vector_len_ref * 10.0_sp
    do i = 1, 10
      if(i .eq. 1) then
        plottext = "0.1  "
      elseif(i .eq. 2) then
        plottext = "0.2   "
      elseif(i .eq. 3) then
        plottext = "0.3   "
      elseif(i .eq. 4) then
        plottext = "0.4   "
      elseif(i .eq. 5) then
        plottext = "0.5   "
      elseif(i .eq. 6) then
        plottext = "0.6   "
      elseif(i .eq. 7) then
        plottext = "0.7   "
      elseif(i .eq. 8) then
        plottext = "0.8   "
      elseif(i .eq. 9) then
        plottext = "0.9   "
      elseif(i .eq. 10) then
        plottext = "1.0   "
      endif
      plot_x = real(i, kind = sp) * 14.0_sp - 10.0_sp
      plot_y = 20.0_sp
      call pc_setcolor(iwin_plot, color_correlation(1, i), color_correlation(2, i), color_correlation(3, i))
      call pc_setline(iwin_plot, 4)
      call pc_vector(iwin_plot, plot_x, plot_y, 0.0_sp, vector_len, vector_width, vector_head1, vector_head2, 1)
      call pc_setcolor(iwin_plot, 0, 0, 0)
      plot_x = plot_x + 6.0_sp
      if(i .ne. 10) call pc_text(iwin_plot, plot_x, plot_y, 4.0_sp, trim(plottext), 0.0_sp, len(trim(plottext)), 4) 
    enddo

    plot_x = 4.0_sp
    plot_y = 13.0_sp
    call pc_setcolor(iwin_plot, 0, 0, 0)
    vector_len = vector_len_ref * 10.0_sp
    plottext = "3 km/s"
    call pc_vector(iwin_plot, plot_x, plot_y, 0.0_sp, vector_len, vector_width, vector_head1, vector_head2, 1)
    plot_x = plot_x + vector_len + 2.0_sp
    call pc_text(iwin_plot, plot_x, plot_y, 4.0_sp, trim(plottext), 0.0_sp, len(trim(plottext)), 4) 

    plot_x = plot_x + 20.0_sp
    vector_len = vector_len_ref * 20.0_sp
    plottext = "6 km/s"
    call pc_setline(iwin_plot, 4)
    call pc_vector(iwin_plot, plot_x, plot_y, 0.0_sp, vector_len, vector_width, vector_head1, vector_head2, 1)
    plot_x = plot_x + vector_len + 2.0_sp
    call pc_text(iwin_plot, plot_x, plot_y, 4.0_sp, trim(plottext), 0.0_sp, len(trim(plottext)), 4) 

    plot_x = plot_x + 20.0_sp
    vector_len = vector_len_ref * 30.0_sp
    plottext = "9 km/s"
    call pc_setline(iwin_plot, 4)
    call pc_vector(iwin_plot, plot_x, plot_y, 0.0_sp, vector_len, vector_width, vector_head1, vector_head2, 1)
    plot_x = plot_x + vector_len + 2.0_sp
    call pc_text(iwin_plot, plot_x, plot_y, 4.0_sp, trim(plottext), 0.0_sp, len(trim(plottext)), 4) 

    plot_x = plot_x + 20.0_sp
    vector_len = vector_len_ref * 40.0_sp
    plottext = "12km/s"
    call pc_setline(iwin_plot, 4)
    call pc_vector(iwin_plot, plot_x, plot_y, 0.0_sp, vector_len, vector_width, vector_head1, vector_head2, 1)
    plot_x = plot_x + vector_len + 2.0_sp
    call pc_text(iwin_plot, plot_x, plot_y, 4.0_sp, trim(plottext), 0.0_sp, len(trim(plottext)), 4) 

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
    call pc_text(iwin_plot, plot_x, plot_y, 4.0, trim(likelihood_legend_normalize_c), 0.0, &
    &            len(trim(likelihood_legend_normalize_c)), 5) 
    call pc_flush(iwin_plot)

    return
  end subroutine plot_legend

  subroutine plot_eplist(iwin_plot, epicenter_info, plot_x, plot_y)
    use nrtype, only : sp
    implicit none

    integer,            intent(in) :: iwin_plot
    character(len = *), intent(in) :: epicenter_info
    real(kind = sp), intent(inout) :: plot_x, plot_y

    call pc_text(iwin_plot, plot_x, plot_y, 6.0, trim(epicenter_info), 0.0, len(trim(epicenter_info)), 7)
    plot_y = plot_y - plot_dy_eplist
 
    return
 end subroutine plot_eplist    

end module plotmodule
