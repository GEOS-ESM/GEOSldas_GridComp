! 
! this file contains subroutines for reading and processing observations 
! for the GEOS5 land EnKF update algorithm
!
! reichle,  27 Jan 2005
! reichle,  10 Jan 2011 - replaced "UVA" with "LPRM"
! reichle,   1 Jul 2015 - clarified definition of obs time stamp 
!                          (J2000 seconds w/ 'TT12' epoch)
! lcandre2, 10 Jul 2021 - confirmed and cleaned up MODIS obs

! added work_path to inputs of many subroutines so that "tmpfname"
! (needed several times for reading AMSR-E hdf files) is distinct for each job
! reichle, 27 Aug 2005

! *********************************************************************

module clsm_ensupd_read_obs
  
  use, intrinsic :: iso_c_binding,      ONLY:     &
       c_char
  
  use, intrinsic :: iso_fortran_env,    ONLY:     &
       int16, REAL64
  
  use MAPL_BaseMod,                     ONLY:     &
       MAPL_UNDEF

  use MAPL_ConstantsMod,                ONLY:     &
       MAPL_TICE
  
  use io_hdf5,                          ONLY:     &
       hdf5read
  
  use hdf4_fortran_api,                 ONLY:     &
       hopen, hclose, vfstart, vsfatch,           &
       vsqfnelt, vsfseek, vsfsfld,                &
       vsfread, vsfdtch, vfend,                   &
       sfstart, sfn2index, sfselect,              &
       sfginfo, sfrdata, sfendacc, sfend,         &
       sffattr, sfgainfo, sfrcatt,                &
       DFNT_UCHAR8, DFNT_CHAR8
  
  use MAPL,                             ONLY:     &
       MAPL_ease_convert,                         &
       MAPL_ease_extent
  
  use LDAS_ensdrv_globals,              ONLY:     &
       logit,                                     &
       logunit,                                   &
       nodata_tolfrac_generic
  
  use clsm_ensupd_glob_param,           ONLY:     &
       unitnum_obslog

  use LDAS_DateTimeMod,                 ONLY:     &
       date_time_type,                            &
       augment_date_time,                         &
       get_dofyr_pentad,                          &
       datetime_le_refdatetime,                   &
       datetime_lt_refdatetime,                   &
       date_time2string,                          &
       datetime_to_J2000seconds

  use enkf_types,                       ONLY:     &
       obs_type,                                  &
       obs_param_type

  use LDAS_TilecoordType,               ONLY:     &
       tile_coord_type,                           &
       grid_def_type

  use clsm_ensdrv_drv_routines,         ONLY:     &
       f2l_real,                                  &
       f2l_real8,                                 &
       f2l_logical
  
  use LDAS_TilecoordRoutines,           ONLY:     &
       get_tile_num_from_latlon

  use ESMF,                             ONLY:     &
       ESMF_Grid
  
  use LDAS_ensdrv_mpi,                  ONLY:     &
       root_proc,                                 &
       numprocs,                                  &
       mpicomm,                                   &
       MPI_obs_type,                              &
       mpierr

  use LDAS_exceptionsMod,               ONLY:     &
       ldas_abort,                                &
       ldas_warn,                                 &
       LDAS_GENERIC_ERROR,                        &
       LDAS_GENERIC_WARNING

  use clsm_ensupd_upd_routines,         ONLY:     &
       dist_km2deg

  use cygnss_preprocessed_obs,          ONLY:     &
       cygnss_l1_obs_J2000
  
  implicit none

  include 'mpif.h'  
  
  private
  
  public :: collect_obs  

contains
 
  ! *****************************************************************

  subroutine read_obs_nc_check(status, caller, context)

    use netcdf
    implicit none

    integer,      intent(in) :: status
    character(*), intent(in) :: caller
    character(*), intent(in) :: context

    character(len=400) :: err_msg

    if (status /= nf90_noerr) then
       err_msg = trim(context) // ': ' // trim(nf90_strerror(status))
       call ldas_abort(LDAS_GENERIC_ERROR, caller, err_msg)
    end if

  end subroutine read_obs_nc_check


  ! *****************************************************************

  subroutine read_obs_nc_check_var_dims(ncid, varid, expected_dimids, caller, varname)

    use netcdf
    implicit none

    integer,                  intent(in) :: ncid, varid
    integer, dimension(:),    intent(in) :: expected_dimids
    character(*),             intent(in) :: caller
    character(*),             intent(in) :: varname

    integer :: i, ndims
    integer, dimension(NF90_MAX_VAR_DIMS) :: dimids

    character(len=400) :: err_msg

    call read_obs_nc_check(nf90_inquire_variable(ncid, varid, ndims=ndims, dimids=dimids), &
         caller, 'inquire ' // trim(varname))

    if (ndims /= size(expected_dimids)) then
       err_msg = trim(varname) // ' has unexpected number of dimensions'
       call ldas_abort(LDAS_GENERIC_ERROR, caller, err_msg)
    end if

    do i=1,ndims

       if (dimids(i) /= expected_dimids(i)) then
          err_msg = trim(varname) // ' has unexpected dimension order'
          call ldas_abort(LDAS_GENERIC_ERROR, caller, err_msg)
       end if

    end do

  end subroutine read_obs_nc_check_var_dims


  ! *****************************************************************

  subroutine read_ae_l2_sm_hdf( &
       N_files, fnames, N_data, lon, lat, ae_l2_sm, ease_col, ease_row )
 
    ! read soil moisture data from one or more AMSR-E Land hdf files
    !
    ! return ONLY valid data points (ie. excluding no-data-values)
    ! that also pass initial QC (based on "Surface Type" QC flag and on 
    ! Heterogeneity_Index )
    !
    ! reichle, 20 Sep 2005 - added "Surface Type" QC flag
    ! reichle, 17 Nov 2005 - replace hdp with call to hdf library
    ! reichle,  8 Feb 2006 - optionally read EASE row- and column index
    !                      - added Heterogeneity_Index QC
    ! reichle, 10 Jan 2011 - revised "Surface Type" QC flag

    implicit none

    integer, intent(in) :: N_files

    character(*), dimension(N_files), intent(in) :: fnames
    
    integer, intent(out) :: N_data
    
    real, dimension(:), pointer :: lon, lat, ae_l2_sm  ! output
    
    integer, dimension(:), pointer, optional :: ease_col, ease_row ! output
    
    ! local parameters
    
    integer, parameter :: N_fields = 7
    
    character(19), dimension(N_fields), parameter :: field_names = (/ &
         'Longitude          ',        &      ! 1
         'Latitude           ',        &      ! 2
         'Surface_Type       ',        &      ! 3
         'Soil_Moisture      ',        &      ! 4
         'Row_Index          ',        &      ! 5
         'Column_Index       ',        &      ! 6
         'Heterogeneity_Index'  /)            ! 7
    
    real, parameter :: scale_fac_Soil_Moisture       = 1000.0;
    
    integer, parameter :: nodata = -9999     ! NOTE: integer
    
    ! Initial QC:
    !
    ! "Surface_Type": Only "low vegetation" or "moderate vegetation" (and no precip, 
    ! frozen ground, etc) passes.  
    !
    ! "Heterogeneity_Index": Discard all pixels with 
    !       Heterogeneity_Index>max_Heterogeneity_Index 
    ! because they are likely mixed land/water pixels.  See matlab code
    ! "detect_coast_in_AMSRE_Land.m"
    ! in land01:/home/reichle/NSIPP/AMSR/AMSR_E_Land/matlab/
    ! In this subroutine, Heterogeneity_Index is used on its raw form and 
    ! never scaled into units of Kelvin.
    !
    ! Further info:
    ! http://nsidc.org/data/docs/daac/ae_land_l2b_soil_moisture.gd.html
    ! http://nsidc.org/data/amsre/versions.html
    ! -reichle, 20 Sep 2005
    ! -reichle,  8 Feb 2006
    
    integer, parameter :: max_Heterogeneity_Index      = 500 ! = 5 Kelvin
    
    ! declarations of hdf-related parameters and variables
    
    integer, dimension(N_files) :: file_id, vdata_id 
    
    integer :: status, n_read, n_records, record_pos
    
    integer, parameter :: num_dds_block = 0  ! only important for writing hdf
    
    integer, parameter :: vdata_ref = 7      ! works for AMSRE_L2_Land
    
    integer, parameter :: DFACC_READ     = 1 ! from hdf.inc
    integer, parameter :: FULL_INTERLACE = 0 ! from hdf.inc
        
    ! local variables

    logical :: must_stop
    
    integer, dimension(N_files) :: N_data_tmp
    
    integer :: i, j, k, k_off
    
    integer, dimension(:), allocatable :: surface_type_qc_flag
    integer, dimension(:), allocatable :: Heterogeneity_Index
    
    integer(int16), dimension(:), allocatable :: tmpint2vec
    real,           dimension(:), allocatable :: tmprealvec
    
    character(len=*), parameter :: Iam = 'read_ae_l2_sm_hdf'
    character(len=400) :: err_msg

    ! -------------------------------------------------------------
    
    ! determine number of data to be read from each file
    
    do j=1,N_files
       
       ! open and "start" hdf file 

       file_id(j) = hopen( fnames(j), DFACC_READ, num_dds_block )  
       
       status = vfstart(file_id(j))
         
       ! select vdata block that contains fields of interest
       
       vdata_id(j) = vsfatch(file_id(j), vdata_ref, 'r') 
       
       ! determine number of records in vdata
       
       status = vsqfnelt(vdata_id(j), n_records)
       
       N_data_tmp(j) = n_records
       
    end do
    
    ! allocate pointers (must be deallocated outside this subroutine)
    
    must_stop = .false.
    
    if ( associated(lon) .or. associated(lat) .or. associated(ae_l2_sm) ) then
       must_stop = .true.
    end if
    
    if ( present(ease_col) ) then         
       if (associated(ease_col))  must_stop = .true.
    end if
    
    if ( present(ease_row) ) then
       if (associated(ease_row))  must_stop = .true.
    end if
    
    if (must_stop) then      
       err_msg = 'output pointers must not be associated/allocated on input.'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if
    
    N_data = sum(N_data_tmp)
    
    allocate(lon(N_data))
    allocate(lat(N_data))
    if (present(ease_col))  allocate(ease_col(N_data))
    if (present(ease_row))  allocate(ease_row(N_data))
    allocate(ae_l2_sm(N_data))
    
    allocate(surface_type_qc_flag(N_data))
    allocate(Heterogeneity_Index(N_data))

    ! read hdf data into arrays, concatenate data from N_files files
    
    k_off = 0
    
    do j=1,N_files
       
       allocate(tmprealvec(N_data_tmp(j)))
       allocate(tmpint2vec(N_data_tmp(j)))
       
       do i=1,N_fields
          
          ! go to start of record (zero-based count)
          
          record_pos = vsfseek(vdata_id(j), 0)
          
          ! pick the field to be read
          
          status = vsfsfld(vdata_id(j), field_names(i))
          
          ! read data
          
          select case (i)
             
          case (1)
             
             n_read = vsfread( vdata_id(j), tmprealvec, &
                  N_data_tmp(j), FULL_INTERLACE)
             
             lon(k_off+1:k_off+N_data_tmp(j)) = tmprealvec
             
          case (2)
             
             n_read = vsfread( vdata_id(j), tmprealvec, &
                  N_data_tmp(j), FULL_INTERLACE)
             
             lat(k_off+1:k_off+N_data_tmp(j)) = tmprealvec
             
          case (3)
             
             n_read = vsfread( vdata_id(j) ,tmpint2vec, &
                  N_data_tmp(j), FULL_INTERLACE)

             surface_type_qc_flag(k_off+1:k_off+N_data_tmp(j)) = tmpint2vec
             
             ! overwrite surface_type_qc_flag with common pass/fail
             ! (negative number -1 means fail)
             
             do k=1,N_data_tmp(j)

                ! keep only data with
                !
                !  surface_type_qc_flag=128  ("moderate veg", and no other bits set)
                !  surface_type_qc_flag=256  ("low veg",      and no other bits set)
                !
                ! http://nsidc.org/data/docs/daac/ae_land_l2b_soil_moisture.gd.html
                
                if (.not. (                                           &
                     (surface_type_qc_flag(k+k_off)==128)  .or.       &
                     (surface_type_qc_flag(k+k_off)==256)       )  )  &
                     surface_type_qc_flag(k+k_off) = -1
                
             end do
             
          case (4)
             
             n_read = vsfread(vdata_id(j), tmpint2vec, &
                  N_data_tmp(j), FULL_INTERLACE)
             
             do k=1,N_data_tmp(j)
                if (tmpint2vec(k)/=nodata) then
                   ae_l2_sm(k+k_off) = real(tmpint2vec(k)) / &
                        scale_fac_Soil_Moisture
                else
                   ae_l2_sm(k+k_off) = real(tmpint2vec(k))
                end if
             end do
             
          case (5)
             
             if (present(ease_row)) then
                
                n_read = vsfread( vdata_id(j) ,tmpint2vec, &
                     N_data_tmp(j), FULL_INTERLACE)
                
                ease_row(k_off+1:k_off+N_data_tmp(j)) = tmpint2vec
                
             end if
             
          case (6)
             
             if (present(ease_col)) then
                
                n_read = vsfread( vdata_id(j) ,tmpint2vec, &
                     N_data_tmp(j), FULL_INTERLACE)
                
                ease_col(k_off+1:k_off+N_data_tmp(j)) = tmpint2vec
                
             end if
             
          case (7)
             
             n_read = vsfread( vdata_id(j) ,tmpint2vec, &
                  N_data_tmp(j), FULL_INTERLACE)
             
             Heterogeneity_Index(k_off+1:k_off+N_data_tmp(j)) = tmpint2vec
             
          case default
             
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'unknown case')

          end select
          
          if (n_read/=N_data_tmp(j)) then
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'ERROR reading hdf')
          end if
          
       end do
       
       ! clean up

       deallocate(tmprealvec)
       deallocate(tmpint2vec)
       
       ! close hdf files
       
       status = vsfdtch(vdata_id(j))
  
       status = vfend(file_id(j))
       
       status = hclose(file_id(j))
       
       ! prepare next j
       
       k_off = k_off + N_data_tmp(j)
       
    end do
    
    ! -------------------------------------
    !
    ! eliminate no-data-values and data that fail initial QC
    
    j = 0
    
    do i=1,N_data
       
       if ( (ae_l2_sm(i)>0.)             .and.         &  ! any neg is nodata
            (surface_type_qc_flag(i)>=0) .and.         &  ! any neg is fail
            (Heterogeneity_Index(i)<=max_Heterogeneity_Index) &
            ) then     
          
          j=j+1
          
          ae_l2_sm(j) = ae_l2_sm(i)
          lon(j)      = lon(i)
          lat(j)      = lat(i)
          if (present(ease_col))  ease_col(j) = ease_col(i)
          if (present(ease_row))  ease_row(j) = ease_row(i)
          
       end if
       
    end do
    
    N_data = j
    
    deallocate(surface_type_qc_flag)
    deallocate(Heterogeneity_Index)

  end subroutine read_ae_l2_sm_hdf
    
  ! *****************************************************************
  
  subroutine read_obs_ae_l2_sm(                                  &
       work_path, exp_id,                                        &
       date_time, dtstep_assim, N_catf, tile_coord_f,            &
       obs2tile_grid_f, tile_grid_g_ESMF,                        &
       N_tile_in_cell_ij, tile_num_in_cell_ij,                   &
       this_obs_param,                                           &
       found_obs, ae_l2_sm, std_ae_l2_sm )
    
    ! Read observations of surface soil moisture from AMSR-E L2 files
    ! Set flag "found_obs" to true if observations are available 
    !  for assimilation.
    !
    ! If there are N > 1 observations in a given tile,
    ! a "super-observation" is computed by averaging the N observations
    !
    ! inputs to this subroutine:
    !  date_time = current model date and time 
    !  N_catf    = number of catchments in domain
    !
    ! reichle, 25 Jul 2005
    !
    ! --------------------------------------------------------------------
        
    implicit none
    
    ! inputs:
    
    character(*),  intent(in) :: work_path
    character(*),  intent(in) :: exp_id

    type(date_time_type), intent(in) :: date_time
    
    integer, intent(in) :: dtstep_assim, N_catf
    
    type(tile_coord_type), dimension(:), pointer :: tile_coord_f  ! input
    
    type(grid_def_type), intent(in) :: obs2tile_grid_f

    type(ESMF_Grid),     intent(in) :: tile_grid_g_ESMF   ! needed for obs-to-tile mapping in cube-sphere tile space    
    
    integer, dimension(obs2tile_grid_f%N_lon,obs2tile_grid_f%N_lat), intent(in) :: &
         N_tile_in_cell_ij
    
    integer, dimension(:,:,:), pointer :: tile_num_in_cell_ij   ! input

    type(obs_param_type), intent(in) :: this_obs_param
    
    ! outputs:
    
    real,    intent(out), dimension(N_catf) :: ae_l2_sm
    real,    intent(out), dimension(N_catf) :: std_ae_l2_sm
    logical, intent(out)                    :: found_obs
    
    ! ---------------
    
    ! locals
    
    ! AMSR_E_L2_Land files are available for approximately 50min periods
    ! covering one ascending or descending swath.  The filename indicates
    ! the start time of the swath
    ! "ae_time_offset" is used to find the mean time of the the interval
    ! which is approximately the time of the equator overpass.
    ! This time is assigned to all observations of the swath.
    
    integer, parameter :: ae_time_offset = 1500   ! 25 minutes in seconds
    
    character(4)   :: DDHH
    character(6)   :: YYYYMM
    character(8)   :: date_string
    character(10)  :: time_string
    character(300) :: tmpfname, tmpfname2
    character(400) :: cmd

    type(date_time_type) :: date_time_tmp
    
    integer :: i, ind, N_tmp, N_files

    character(300), dimension(:), allocatable :: fnames
    
    real,    dimension(:), pointer :: tmp_obs, tmp_lat, tmp_lon
    integer, dimension(:), pointer :: tmp_tile_num
    
    integer, dimension(N_catf) :: N_obs_in_tile    

    character(len=*), parameter :: Iam = 'read_obs_ae_l2_sm'

    ! -------------------------------------------------------------------
    
    nullify( tmp_obs, tmp_lat, tmp_lon, tmp_tile_num )    
    
    ! ---------------
    
    ! initialize
    
    found_obs = .false.

    ! find files that are within half-open interval 
    ! [date_time-dtstep_assim/2,date_time+dtstep_assim/2)
    
    date_time_tmp = date_time    
    
    call augment_date_time( -(dtstep_assim/2 + ae_time_offset), date_time_tmp )
    
    ! get tmp file name and remove file if it exists
    
    call date_and_time(date_string, time_string)  ! f90 intrinsic function
    
    tmpfname = trim(work_path) // '/' // 'tmp.' // trim(exp_id) &
         // '.' // date_string // time_string

    cmd = '/bin/rm -f ' // tmpfname 
    
    call Execute_command_line(trim(cmd))
    
    ! identify all files within current assimilation interval
    ! (list all files within hourly intervals)
    
    do i=1,(dtstep_assim/3600)
       
       write (YYYYMM,'(i6.6)') date_time_tmp%year*100 + date_time_tmp%month
       write (DDHH,  '(i4.4)') date_time_tmp%day *100 + date_time_tmp%hour
       
       cmd = 'ls ' // trim(this_obs_param%path) // '/' // YYYYMM(1:4) // &
            '/M' // YYYYMM(5:6) // '/' // trim(this_obs_param%name) &
            // '*' // YYYYMM // DDHH // '*'
       
       if     (trim(this_obs_param%descr)=='ae_l2_sm_a') then
          
          cmd = trim(cmd) // '_A.hdf'
          
       elseif (trim(this_obs_param%descr)=='ae_l2_sm_d') then
          
          cmd = trim(cmd) // '_D.hdf'
          
       else
          
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'unknown descr')

       end if
       
       cmd = trim(cmd) // ' >> ' // trim(tmpfname)
       
       call Execute_command_line(trim(cmd))
       
       call augment_date_time( 3600, date_time_tmp )
       
    end do
    
    ! find out how many need to be read
    
    tmpfname2 = trim(tmpfname) // '.wc'
    
    cmd = 'wc -w ' // trim(tmpfname) // ' > ' // trim(tmpfname2)
    
    call Execute_command_line(trim(cmd))
    
    open(10, file=tmpfname2, form='formatted', action='read')
    
    read(10,*) N_files
    
    close(10,status='delete')
    
    ! load file names into "fnames"
    
    open(10, file=tmpfname,  form='formatted', action='read')
    
    if (N_files>0) then
       
       allocate(fnames(N_files))
       
       do i=1,N_files
          read(10,'(a)') fnames(i)
       end do
       
    end if
    
    close(10,status='delete')
    
    ! read observations:
    !
    ! 1.) read N_tmp observations and their lat/lon info from file
    ! 2.) for each observation
    !     a) determine grid cell that contains lat/lon
    !     b) determine tile within grid cell that contains lat/lon
    ! 3.) compute super-obs for each tile from all obs w/in that tile
    !
    ! ----------------------------------------------------------------
    !
    ! 1.) read N_tmp observations and their lat/lon info from file

    if (N_files>0) then

       call read_ae_l2_sm_hdf( &
            N_files, fnames, &
            N_tmp, tmp_lon, tmp_lat, tmp_obs )
              
       if (logit) then
          
          write (logunit,*) 'read_obs_ae_l2_sm: read ', N_tmp,  &
               ' at date_time = ', date_time, ' from '
          do i=1,N_files
             write (logunit,*) trim(fnames(i))
          end do
          write (logunit,*) '----------'
          
       end if

       deallocate(fnames)

    else
       
       N_tmp = 0
       
    end if

    ! ------------------------------------------------------------------

    ! note QC and no-data-value block in subroutine read_ae_l2_sm_hdf()
    
    ! ------------------------------------------------------------------
    !
    ! 2.) for each observation
    !     a) determine grid cell that contains lat/lon
    !     b) determine tile within grid cell that contains lat/lon

    if (N_tmp>0) then
       
       allocate(tmp_tile_num(N_tmp))
       
       call get_tile_num_for_obs(N_catf, tile_coord_f,               &
            obs2tile_grid_f, tile_grid_g_ESMF,                       &
            N_tile_in_cell_ij, tile_num_in_cell_ij,                  &
            N_tmp, tmp_lat, tmp_lon,                                 &
            this_obs_param,                                          &
            tmp_tile_num )
       
       
       ! ----------------------------------------------------------------
       !
       ! 3.) compute super-obs for each tile from all obs w/in that tile
       !     (also eliminate observations that are not in domain)
       
       ae_l2_sm = 0.
       N_obs_in_tile  = 0
       
       do i=1,N_tmp
          
          ind = tmp_tile_num(i)   ! 1<=tmp_tile_num<=N_catf (unless nodata)
          
          if (ind>0) then         ! this step eliminates obs outside domain
             
             ae_l2_sm(ind) = ae_l2_sm(ind) + tmp_obs(i)
             
             N_obs_in_tile(ind) = N_obs_in_tile(ind) + 1
             
          end if
          
       end do
       
       ! normalize
       
       do i=1,N_catf
          
          if (N_obs_in_tile(i)>1) then
             
             ae_l2_sm(i) = ae_l2_sm(i)/real(N_obs_in_tile(i))
          
          elseif (N_obs_in_tile(i)==0) then
             
             ae_l2_sm(i) = this_obs_param%nodata
             
          end if
          
       end do
       
       ! clean up
       
       if (associated(tmp_tile_num)) deallocate(tmp_tile_num)
       
       ! --------------------------------
       
       ! set observation error standard deviation
       
       do i=1,N_catf
          std_ae_l2_sm(i) = this_obs_param%errstd
       end do
       
       ! --------------------------------
       
       if (any(N_obs_in_tile>0)) then
          
          found_obs = .true.
          
       else 
          
          found_obs = .false.
          
       end if
       
    end if
    
    ! clean up
    
    if (associated(tmp_obs))      deallocate(tmp_obs)
    if (associated(tmp_lon))      deallocate(tmp_lon)
    if (associated(tmp_lat))      deallocate(tmp_lat)

  end subroutine read_obs_ae_l2_sm
  
  ! ***************************************************************************

  subroutine read_ae_sm_LPRM_bin( &
       this_obs_param, N_files, fnames, N_data, lon, lat, ae_sm_LPRM, ease_col, ease_row )
    
    ! read soil moisture data from one or more AMSR-E LPRM bin files
    !
    ! return ONLY valid data points (ie. excluding no-data-values)
    ! 
    ! no QC in addition to what was done in matlab-preprocessing
    !
    ! reichle, 20 Feb 2009
    
    implicit none
    
    type(obs_param_type), intent(in) :: this_obs_param
    
    integer, intent(in) :: N_files
    
    character(*), dimension(N_files), intent(in) :: fnames
    
    integer, intent(out) :: N_data
    
    real, dimension(:), pointer :: lon, lat, ae_sm_LPRM  ! output
    
    integer, dimension(:), pointer, optional :: ease_col, ease_row ! output
    
    ! local variables
    
    logical :: must_stop
    
    integer, dimension(N_files) :: N_data_tmp
    
    integer :: i, j, k_off
    
    integer, dimension(:), allocatable :: tmpintvec
    real,    dimension(:), allocatable :: tmprealvec

    character(len=*), parameter :: Iam = 'read_ae_sm_LPRM_bin'
    character(len=400) :: err_msg
    
    ! -------------------------------------------------------------
    
    ! make sure pointers are not allocated or associated
    
    must_stop = .false.
    
    if ( associated(lon) .or. associated(lat) .or. associated(ae_sm_LPRM) ) then
       must_stop = .true.
    end if
    
    if ( present(ease_col) ) then         
       if (associated(ease_col))  must_stop = .true.
    end if
    
    if ( present(ease_row) ) then
       if (associated(ease_row))  must_stop = .true.
    end if
    
    if (must_stop) then
       err_msg = 'output pointers must not be associated/allocated on input'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    ! determine number of data to be read from each file
    
    N_data = 0
    
    do j=1,N_files
       
       ! open file 
       
       open( 10, file=trim(fnames(j)), form='unformatted',convert='big_endian', action='read' )
       
       read( 10) N_data_tmp(j)
       
       close(10, status='keep')
       
    end do
    
    ! allocate pointers (must be deallocated outside this subroutine!)
    
    N_data = sum(N_data_tmp)
    
    allocate(lon(N_data))
    allocate(lat(N_data))
    if (present(ease_col))  allocate(ease_col(N_data))
    if (present(ease_row))  allocate(ease_row(N_data))
    allocate(ae_sm_LPRM(N_data))
    
    ! read data into arrays, concatenate data from N_files files
    
    ! format of AMSR_sm_LPRM_EASE_bin files:
    !
    ! record  1 -- N_data            int*4
    ! record  2 -- lon(  1:N_data)   real*4    
    ! record  3 -- lat(  1:N_data)   real*4    
    ! record  4 -- sm_C( 1:N_data)   real*4    
    ! record  5 -- sm_X( 1:N_data)   real*4    
    ! record  6 -- od_C( 1:N_data)   real*4    
    ! record  7 -- od_X( 1:N_data)   real*4    
    ! record  8 -- res_C(1:N_data)   real*4    
    ! record  9 -- res_X(1:N_data)   real*4    
    ! record 10 -- ts_C( 1:N_data)   real*4       
    ! record 11 -- ts_X( 1:N_data)   real*4        
    ! record 12 -- rfi_C(1:N_data)   int*4    
    ! record 13 -- rfi_X(1:N_data)   int*4    
    ! record 14 -- ind_i(1:N_data)   int*4    zero-based (!) EASE row index
    ! record 15 -- ind_j(1:N_data)   int*4    zero-based (!) EASE col index
    ! record 16 -- time( 1:N_data)   real*4   minutes since beginning of half-orbit
        
    k_off = 0
    
    do j=1,N_files
       
       allocate(tmprealvec(N_data_tmp(j)))
       
       if (present(ease_col))  allocate(tmpintvec(N_data_tmp(j)))
       
       open (10, file=trim(fnames(j)),  form='unformatted',convert='big_endian', action='read' )
       
       ! re-read N_data
       
       read (10) N_data_tmp(j)       
       
       ! read data as needed 
       
       read (10) tmprealvec; lon(k_off+1:k_off+N_data_tmp(j)) = tmprealvec    
       read (10) tmprealvec; lat(k_off+1:k_off+N_data_tmp(j)) = tmprealvec    
       
       if      (this_obs_param%descr(13:14)=='_C') then
          
          read (10) tmprealvec; ae_sm_LPRM(k_off+1:k_off+N_data_tmp(j)) = tmprealvec
          read (10) ! skip sm_X
          
       else if (this_obs_param%descr(13:14)=='_X') then
          
          read (10) ! skip sm_C
          read (10) tmprealvec; ae_sm_LPRM(k_off+1:k_off+N_data_tmp(j)) = tmprealvec
          
       else          
          
          err_msg = 'unknown descr, ' // this_obs_param%descr
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          
       end if
       
       if (present(ease_col) .and. present(ease_row)) then
          
          read (10) ! skip od_C
          read (10) ! skip od_X
          read (10) ! skip res_C
          read (10) ! skip res_X
          read (10) ! skip ts_C
          read (10) ! skip ts_X
          read (10) ! skip rfi_C
          read (10) ! skip rfi_X
          
          read (10) tmpintvec; ease_col(k_off+1:k_off+N_data_tmp(j)) = tmpintvec
          read (10) tmpintvec; ease_row(k_off+1:k_off+N_data_tmp(j)) = tmpintvec
          
          ! read (10)  ! skip time
          
       end if
       
       ! clean up
       
       close(10, status='keep')
       
       deallocate(tmprealvec)
       if (allocated(tmpintvec))  deallocate(tmpintvec)
       
       ! prepare next j
       
       k_off = k_off + N_data_tmp(j)
       
    end do
    
    ! -------------------------------------
    !
    ! eliminate no-data-values 
    
    j = 0
    
    do i=1,N_data
       
       if (ae_sm_LPRM(i)>0.) then                     ! any neg is nodata
          
          j=j+1
          
          ae_sm_LPRM(j) = ae_sm_LPRM(i)
          lon(j)       = lon(i)
          lat(j)       = lat(i)
          if (present(ease_col))  ease_col(j) = ease_col(i)
          if (present(ease_row))  ease_row(j) = ease_row(i)
          
       end if
       
    end do
    
    N_data = j
    
  end subroutine read_ae_sm_LPRM_bin
  
  ! *****************************************************************
  
  subroutine read_obs_ae_sm_LPRM(                                &
       work_path, exp_id,                                        &
       date_time, dtstep_assim, N_catf, tile_coord_f,            &
       obs2tile_grid_f, tile_grid_g_ESMF,                        &
       N_tile_in_cell_ij, tile_num_in_cell_ij,                   &
       this_obs_param,                                           &
       found_obs, ae_sm_LPRM, std_ae_sm_LPRM )
    
    ! Read observations of surface soil moisture from AMSR-E sm LPRM files
    ! (Richard de Jeu, Vrije Universiteit Amsterdam)
    ! Set flag "found_obs" to true if observations are available 
    !  for assimilation.
    !
    ! If there are N > 1 observations in a given tile,
    ! a "super-observation" is computed by averaging the N observations
    !
    ! inputs to this subroutine:
    !  date_time = current model date and time 
    !  N_catf    = number of catchments in domain
    !
    ! reichle, 20 Feb 2009
    !
    ! --------------------------------------------------------------------
        
    implicit none
    
    ! inputs:
    
    character(*), intent(in) :: work_path
    character(*),  intent(in) :: exp_id

    type(date_time_type), intent(in) :: date_time
    
    integer, intent(in) :: dtstep_assim, N_catf
    
    type(tile_coord_type), dimension(:), pointer :: tile_coord_f  ! input
    
    type(grid_def_type), intent(in) :: obs2tile_grid_f

    type(ESMF_Grid),     intent(in) :: tile_grid_g_ESMF   ! needed for obs-to-tile mapping in cube-sphere tile space    
    
    integer, dimension(obs2tile_grid_f%N_lon,obs2tile_grid_f%N_lat), intent(in) :: &
         N_tile_in_cell_ij
    
    integer, dimension(:,:,:), pointer :: tile_num_in_cell_ij   ! input

    type(obs_param_type), intent(in) :: this_obs_param
    
    ! outputs:
    
    real,    intent(out), dimension(N_catf) :: ae_sm_LPRM
    real,    intent(out), dimension(N_catf) :: std_ae_sm_LPRM
    logical, intent(out)                    :: found_obs
    
    ! ---------------
    
    ! locals
    
    ! AMSR_E_L2_Land files are available for approximately 50min periods
    ! covering one ascending or descending swath.  The filename indicates
    ! the start time of the swath
    ! "ae_time_offset" is used to find the mean time of the the interval
    ! which is approximately the time of the equator overpass.
    ! This time is assigned to all observations of the swath.
    
    integer, parameter :: ae_time_offset = 1500   ! 25 minutes in seconds
    
    character(4)   :: DDHH
    character(6)   :: YYYYMM
    character(8)   :: date_string
    character(10)  :: time_string
    character(300) :: tmpfname, tmpfname2
    character(400) :: cmd

    type(date_time_type) :: date_time_tmp
    
    integer :: i, ind, N_tmp, N_files

    character(300), dimension(:), allocatable :: fnames
    
    real,    dimension(:), pointer :: tmp_obs, tmp_lat, tmp_lon
    integer, dimension(:), pointer :: tmp_tile_num
    
    integer, dimension(N_catf) :: N_obs_in_tile    

    character(len=*), parameter :: Iam = 'read_obs_ae_sm_LPRM'

    ! -------------------------------------------------------------------
    
    nullify( tmp_obs, tmp_lat, tmp_lon, tmp_tile_num )    
    
    ! ---------------
    
    ! initialize
    
    found_obs = .false.
    
    ! find files that are within half-open interval 
    ! [date_time-dtstep_assim/2,date_time+dtstep_assim/2)
    
    date_time_tmp = date_time    
    
    call augment_date_time( -(dtstep_assim/2 + ae_time_offset), date_time_tmp )
    
    ! get tmp file name and remove file if it exists
    
    call date_and_time(date_string, time_string)  ! f90 intrinsic function
    
    tmpfname = trim(work_path) // '/' // 'tmp.' // trim(exp_id) &
         // '.' // date_string // time_string

    cmd = '/bin/rm -f ' // tmpfname 
    
    call Execute_command_line(trim(cmd))
    
    ! identify all files within current assimilation interval
    ! (list all files within hourly intervals)
    
    do i=1,(dtstep_assim/3600)
       
       write (YYYYMM,'(i6.6)') date_time_tmp%year*100 + date_time_tmp%month
       write (DDHH,  '(i4.4)') date_time_tmp%day *100 + date_time_tmp%hour
       
       cmd = 'ls ' // trim(this_obs_param%path) // '/' // YYYYMM(1:4) // &
            '.' // YYYYMM(5:6) // '/' // trim(this_obs_param%name) &
            // YYYYMM // DDHH(1:2) // '.' // DDHH(3:4) // '??' 
       
       if     (this_obs_param%descr(1:12)=='ae_sm_LPRM_a') then
          
          cmd = trim(cmd) // '_A.bin'
          
       elseif (this_obs_param%descr(1:12)=='ae_sm_LPRM_d') then
          
          cmd = trim(cmd) // '_D.bin'
          
       else
          
          !write (logunit,*) 'read_obs_ae_sm_LPRM(): unknown descr, STOPPING.'
          !stop
          
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'unknown descr')
          
       end if
       
       cmd = trim(cmd) // ' >> ' // trim(tmpfname)
       
       call Execute_command_line(trim(cmd))
       
       call augment_date_time( 3600, date_time_tmp )
       
    end do
    
    ! find out how many need to be read
    
    tmpfname2 = trim(tmpfname) // '.wc'
    
    cmd = 'wc -w ' // trim(tmpfname) // ' > ' // trim(tmpfname2)
    
    call Execute_command_line(trim(cmd))
    
    open(10, file=tmpfname2, form='formatted', action='read')
    
    read(10,*) N_files
    
    close(10,status='delete')
    
    ! load file names into "fnames"
    
    open(10, file=tmpfname,  form='formatted', action='read')
    
    if (N_files>0) then
       
       allocate(fnames(N_files))
       
       do i=1,N_files
          read(10,'(a)') fnames(i)
       end do
       
    end if
    
    close(10,status='delete')
    
    ! read observations:
    !
    ! 1.) read N_tmp observations and their lat/lon info from file
    ! 2.) for each observation
    !     a) determine grid cell that contains lat/lon
    !     b) determine tile within grid cell that contains lat/lon
    ! 3.) compute super-obs for each tile from all obs w/in that tile
    !
    ! ----------------------------------------------------------------
    !
    ! 1.) read N_tmp observations and their lat/lon info from file

    if (N_files>0) then
              
       call read_ae_sm_LPRM_bin( &
            this_obs_param, N_files, fnames, &
            N_tmp, tmp_lon, tmp_lat, tmp_obs )
       
       if (logit) then
          
          write (logunit,*) 'read_obs_ae_sm_LPRM: read ', N_tmp,  &
               ' at date_time = ', date_time, ' from '
          do i=1,N_files
             write (logunit,*) trim(fnames(i))
          end do
          write (logunit,*) '----------'

       end if

       deallocate(fnames)
       
    else
       
       N_tmp = 0
       
    end if
    
    ! ------------------------------------------------------------------

    ! QC is done in matlab pre-processing to bin files
    
    ! ------------------------------------------------------------------
    !
    ! 2.) for each observation
    !     a) determine grid cell that contains lat/lon
    !     b) determine tile within grid cell that contains lat/lon

    if (N_tmp>0) then
       
       allocate(tmp_tile_num(N_tmp))
       
       call get_tile_num_for_obs(N_catf, tile_coord_f,               &
            obs2tile_grid_f, tile_grid_g_ESMF,                       &
            N_tile_in_cell_ij, tile_num_in_cell_ij,                  &
            N_tmp, tmp_lat, tmp_lon,                                 &
            this_obs_param,                                          &
            tmp_tile_num )

       
       ! ----------------------------------------------------------------
       !
       ! 3.) compute super-obs for each tile from all obs w/in that tile
       !     (also eliminate observations that are not in domain)
       
       ae_sm_LPRM = 0.
       N_obs_in_tile  = 0
       
       do i=1,N_tmp
          
          ind = tmp_tile_num(i)   ! 1<=tmp_tile_num<=N_catf (unless nodata)
          
          if (ind>0) then         ! this step eliminates obs outside domain
             
             ae_sm_LPRM(ind) = ae_sm_LPRM(ind) + tmp_obs(i)
             
             N_obs_in_tile(ind) = N_obs_in_tile(ind) + 1
             
          end if
          
       end do
       
       ! normalize
       
       do i=1,N_catf
          
          if (N_obs_in_tile(i)>1) then
             
             ae_sm_LPRM(i) = ae_sm_LPRM(i)/real(N_obs_in_tile(i))
          
          elseif (N_obs_in_tile(i)==0) then
             
             ae_sm_LPRM(i) = this_obs_param%nodata
             
          end if
          
       end do
       
       ! clean up
       
       if (associated(tmp_tile_num)) deallocate(tmp_tile_num)
       
       ! --------------------------------
       
       ! set observation error standard deviation
       
       do i=1,N_catf
          std_ae_sm_LPRM(i) = this_obs_param%errstd
       end do
       
       ! --------------------------------
       
       if (any(N_obs_in_tile>0)) then
          
          found_obs = .true.
          
       else 
          
          found_obs = .false.
          
       end if
       
    end if
    
    ! clean up
    
    if (associated(tmp_obs))      deallocate(tmp_obs)
    if (associated(tmp_lon))      deallocate(tmp_lon)
    if (associated(tmp_lat))      deallocate(tmp_lat)

  end subroutine read_obs_ae_sm_LPRM

  ! *****************************************************************

  subroutine read_obs_sm_ASCAT(                                  &
       work_path, exp_id,                                        &
       date_time, dtstep_assim, N_catf, tile_coord_f,            &
       obs2tile_grid_f, tile_grid_g_ESMF,                        &
       N_tile_in_cell_ij, tile_num_in_cell_ij,                   &
       this_obs_param,                                           &
       found_obs, sm_ASCAT, std_sm_ASCAT )
    
    !---------------------------------------------------------------------
    ! 
    ! Routine to read in ASCAT surface degree of saturation obs. 
    ! Output is found_obs, sm_ASCAT, std_sm_ASCAT 
    !
    ! Reads in obs provided by Wolfgang Wagner (TUW), converted to
    ! once hourly binary files (and projected onto EASE grid). 
    ! Updating to the EUMETSAT BUFR (DGG) files will require a new
    ! reader, and changes to file-name / time-stamping
    !
    !  Draper, May 2011.  
    !  Based on read_obs_ae_sm_LPRM
    !
    ! --------------------------------------------------------------------
        
    implicit none
    
    ! inputs:
    
    character(*), intent(in) :: work_path
    character(*),  intent(in) :: exp_id

    type(date_time_type), intent(in) :: date_time
    
    integer, intent(in) :: dtstep_assim, N_catf
    
    type(tile_coord_type), dimension(:), pointer :: tile_coord_f  ! input
    
    type(grid_def_type), intent(in) :: obs2tile_grid_f

    type(ESMF_Grid),     intent(in) :: tile_grid_g_ESMF   ! needed for obs-to-tile mapping in cube-sphere tile space
    
    integer, dimension(obs2tile_grid_f%N_lon,obs2tile_grid_f%N_lat), intent(in) :: &
         N_tile_in_cell_ij
    
    integer, dimension(:,:,:), pointer :: tile_num_in_cell_ij   ! input

    type(obs_param_type), intent(in) :: this_obs_param
    
    ! outputs:
    
    real,    intent(out), dimension(N_catf) :: sm_ASCAT
    real,    intent(out), dimension(N_catf) :: std_sm_ASCAT
    logical, intent(out)                    :: found_obs
    
    ! ---------------
    
    ! For the files generated from the TUW timseries, each 
    ! file is time-stamped with the time of the observations, rounded
    ! down to the nearest obs 
    ! E(minutes past hour)=30 -> use this as the offset

    ! Will need to be updated if using EUMETSAT BUFR files

    integer, parameter :: ae_time_offset = 1800   ! 30 minutes in seconds
    
    character(4)   :: DDHH
    character(6)   :: YYYYMM
    character(8)   :: date_string
    character(10)  :: time_string
    character(300) :: tmpfname, tmpfname2
    character(400) :: cmd

    type(date_time_type) :: date_time_tmp
    
    integer :: i, ind, N_tmp, N_files

    character(300), dimension(:), allocatable :: fnames
    
    real,    dimension(:), pointer :: tmp_obs, tmp_lat, tmp_lon
    integer, dimension(:), pointer :: tmp_tile_num
    
    integer, dimension(N_catf) :: N_obs_in_tile    

    real, parameter :: tol = 1e-2

    character(len=*), parameter :: Iam = 'read_obs_sm_ASCAT'

    ! -------------------------------------------------------------------
    
    nullify( tmp_obs, tmp_lat, tmp_lon, tmp_tile_num )    
    
    ! ---------------
    
    ! initialize
    
    found_obs = .false.

    ! find files that are within half-open interval 
    ! [date_time-dtstep_assim/2,date_time+dtstep_assim/2)
    
    date_time_tmp = date_time    
    
    call augment_date_time( -(dtstep_assim/2 + ae_time_offset), date_time_tmp )
    
    ! get tmp file name and remove file if it exists
    
    call date_and_time(date_string, time_string)  ! f90 intrinsic function
    
    tmpfname = trim(work_path) // '/' // 'tmp.' // trim(exp_id) &
         // '.' // date_string // time_string

    cmd = '/bin/rm -f ' // tmpfname 
    
    call Execute_command_line(trim(cmd))
    
    ! identify all files within current assimilation interval
    ! (list all files within hourly intervals)
    
    do i=1,(dtstep_assim/3600)
       
       write (YYYYMM,'(i6.6)') date_time_tmp%year*100 + date_time_tmp%month
       write (DDHH,  '(i4.4)') date_time_tmp%day *100 + date_time_tmp%hour
       
       ! TUW files time stamped with hour only. Update for EUMETSAT BUFR
       cmd = 'ls ' // trim(this_obs_param%path) // '/' // YYYYMM(1:4) // &
            '.' // YYYYMM(5:6) // '/' // trim(this_obs_param%name) &
            // YYYYMM // DDHH(1:2) // '.' // DDHH(3:4) !// '??' 
       
       if     (this_obs_param%descr(1:10)=='ASCAT_SM_A') then
          
          cmd = trim(cmd) // '_A.bin'
          
       elseif (this_obs_param%descr(1:10)=='ASCAT_SM_D') then
          
          cmd = trim(cmd) // '_D.bin'
          
       else
          
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'unknown descr')
          
       end if

       cmd = trim(cmd) // ' >> ' // trim(tmpfname)
       
       call Execute_command_line(trim(cmd))
       
       
       call augment_date_time( 3600, date_time_tmp )
       
    end do
    
    ! find out how many need to be read
    
    tmpfname2 = trim(tmpfname) // '.wc'
    
    cmd = 'wc -w ' // trim(tmpfname) // ' > ' // trim(tmpfname2)
    
    call Execute_command_line(trim(cmd))
    
    open(10, file=tmpfname2, form='formatted', action='read')
    
    read(10,*) N_files
    
    close(10,status='delete')
    
    ! load file names into "fnames"
    
    open(10, file=tmpfname,  form='formatted', action='read')
    
    if (N_files>0) then
       
       allocate(fnames(N_files))
       
       do i=1,N_files
          read(10,'(a)') fnames(i)
       end do
       
    end if
    
    close(10,status='delete')
    
    ! read observations:
    !
    ! 1.) read N_tmp observations and their lat/lon info from file
    ! 2.) for each observation
    !     a) determine grid cell that contains lat/lon
    !     b) determine tile within grid cell that contains lat/lon
    ! 3.) compute super-obs for each tile from all obs w/in that tile
    !
    ! ----------------------------------------------------------------
    !
    ! 1.) read N_tmp observations and their lat/lon info from file

    if (N_files>0) then
              
       call read_sm_ASCAT_bin( &
            N_files, fnames, &
            N_tmp, tmp_lon, tmp_lat, tmp_obs )
       
       if (logit) then
          
          write (logunit,*) 'read_obs_sm_ASCAT: read ', N_tmp,  &
               ' at date_time = ', date_time, ' from '
          do i=1,N_files
             write (logunit,*) trim(fnames(i))
          end do
          write (logunit,*) '----------'

       end if

       deallocate(fnames)
       
    else
       
       N_tmp = 0
       
    end if
    
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !
    ! SOME QC SHOULD BE DONE HERE!!!
    !
    ! MAKE SURE no-data-values ARE DEALT WITH
    !
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    
    ! ----------------------------------------------------------------
    !
    ! 2.) for each observation
    !     a) determine grid cell that contains lat/lon
    !     b) determine tile within grid cell that contains lat/lon

    if (N_tmp>0) then
       
       allocate(tmp_tile_num(N_tmp))
       
       call get_tile_num_for_obs(N_catf, tile_coord_f,               &
            obs2tile_grid_f, tile_grid_g_ESMF,                       &
            N_tile_in_cell_ij, tile_num_in_cell_ij,                  &
            N_tmp, tmp_lat, tmp_lon,                                 &
            this_obs_param,                                          &
            tmp_tile_num )
 
       
       ! ----------------------------------------------------------------
       !
       ! 3.) compute super-obs for each tile from all obs w/in that tile
       !     (also eliminate observations that are not in domain)
       
       sm_ASCAT = 0.
       N_obs_in_tile  = 0
       
       do i=1,N_tmp
          
          ind = tmp_tile_num(i)   ! 1<=tmp_tile_num<=N_catf (unless nodata)
          
          if (ind>0) then         ! this step eliminates obs outside domain
             
             sm_ASCAT(ind) = sm_ASCAT(ind) + tmp_obs(i)
             
             N_obs_in_tile(ind) = N_obs_in_tile(ind) + 1
             
          end if
          
       end do
       
       ! normalize
       
       do i=1,N_catf
          
          if (N_obs_in_tile(i)>1) then
             
             sm_ASCAT(i) = sm_ASCAT(i)/real(N_obs_in_tile(i))
          
          elseif (N_obs_in_tile(i)==0) then
             
             sm_ASCAT(i) = this_obs_param%nodata
             
          end if
          
       end do
       
       ! clean up
       
       if (associated(tmp_tile_num)) deallocate(tmp_tile_num)
       
       ! --------------------------------
       
       ! set observation error standard deviation

         do i=1,N_catf
	      std_sm_ASCAT(i) = this_obs_param%errstd
         enddo
       ! --------------------------------
       
       if (any(N_obs_in_tile>0)) then
        
          found_obs = .true.
          
       else 
          
          found_obs = .false.
          
       end if
       
    end if
    
    ! clean up
    
    if (associated(tmp_obs))      deallocate(tmp_obs)
    if (associated(tmp_lon))      deallocate(tmp_lon)
    if (associated(tmp_lat))      deallocate(tmp_lat)

  end subroutine read_obs_sm_ASCAT
  
  ! ****************************************************************************

  subroutine read_obs_sm_ASCAT_EUMET(                                             &
       date_time, dtstep_assim, N_catf, tile_coord_f,                             &
       obs2tile_grid_f, tile_grid_g_ESMF, N_tile_in_cell_ij, tile_num_in_cell_ij, &
       this_obs_param,                                                            &
       found_obs, ASCAT_sm, ASCAT_sm_std, ASCAT_lon, ASCAT_lat, ASCAT_time )
    
    !---------------------------------------------------------------------
    ! 
    ! Routine to read in ASCAT surface degree of saturation (sfds) obs from 
    !   BUFR files for both ascending and descending passes. 
    !
    ! ASCAT_sm and ASCAT_sm_std outputs from this subroutine are in wetness fraction (i.e., 0-1) units!
    !
    ! Read in EUMETSAT level 2 soil moisture product 25 km (SMO), PPF software version 5.0.
    !   Soil moisture derived from re-sampled (spatially averaged) backscatter (sigma0) values
    !   on a 25-km orbit swath grid.  Input data files are in BUFR file format.
    !
    ! EUMETSAT BUFR files contain data for both ascending and descending half-orbits. 
    !   The BUFR field DOMO ("Direction of motion of moving observing platform") could be used to 
    !   separate Asc and Desc.  (The BUFR files do not contain any explicit orbit indicator variable.)
    !   According to Pamela Schoebel-Pattiselanno, EUMETSAT User Services Helpdesk:
    !   "When the value (of DOMO) is between 180 and 270 degrees, it is the descending part 
    !    of the orbit.  When it is between 270 and 360 degrees, it is the ascending part."
    !
    ! Q. Liu,          Nov 2019 - based on read_obs_sm_ASCAT
    ! A. Fox, reichle, Sep 2023 - updated
    ! A. Fox, reichle, Feb 2024 - added ASCAT obs mask
    !
    ! --------------------------------------------------------------------
    
    use netcdf   
    implicit none
    
    ! inputs:
    
    type(date_time_type), intent(in) :: date_time
    
    integer, intent(in) :: dtstep_assim, N_catf
    
    type(tile_coord_type), dimension(:), pointer :: tile_coord_f  ! input
    
    type(grid_def_type), intent(in) :: obs2tile_grid_f

    type(ESMF_Grid),     intent(in) :: tile_grid_g_ESMF   ! needed for obs-to-tile mapping in cube-sphere tile space
    
    integer, dimension(obs2tile_grid_f%N_lon,obs2tile_grid_f%N_lat), intent(in) :: &
         N_tile_in_cell_ij
    
    integer, dimension(:,:,:), pointer :: tile_num_in_cell_ij   ! input

    type(obs_param_type), intent(in) :: this_obs_param
    
    ! outputs:
   
    logical, intent(out)                    :: found_obs

    real,    intent(out), dimension(N_catf) :: ASCAT_sm              ! sfds obs          [fraction]  (i.e., 0-1)
    real,    intent(out), dimension(N_catf) :: ASCAT_sm_std          ! sfds obs err std  [fraction]  (i.e., 0-1)
    real,    intent(out), dimension(N_catf) :: ASCAT_lon, ASCAT_lat
    real*8,  intent(out), dimension(N_catf) :: ASCAT_time            ! J2000 seconds
    
    ! ---------------
    
    ! Each obs file contains ~100-110 minutes (1 full orbit?) of observations (dt_ASCAT_obsfile).
    ! File name indicates start time of swath.  
    
    integer,      parameter :: dt_ASCAT_obsfile = 110*60    ! seconds
    
    integer,      parameter :: N_fnames_max     = 15        ! max number of files per day

    character(4), parameter :: J2000_epoch_id   = 'TT12'    ! see date_time_util.F90
    
    character( 15) :: str_date_time
    character( 80) :: fname_of_fname_list
    character(300) :: tmpfname

    type(date_time_type) :: date_time_tmp
    type(date_time_type) :: date_time_low, date_time_low_fname
    type(date_time_type) :: date_time_up
    type(date_time_type) :: date_time_obs_beg, date_time_obs_end
    
    integer :: ii, ind, N_tmp, N_files, kk, N_obs, N_fnames, N_fnames_tmp, obs_dir_hier
    
    character(300), dimension(:), allocatable :: fnames, tmpfnames
    
    ! --------------------
    !
    ! variables for BUFR read

    real*8, dimension(14) :: tmp_vdata

    integer, parameter :: lnbufr  =     50       ! BUFR file unit number
    integer, parameter :: max_rec =  50000       ! max number of obs after QC (expecting < 6 hr assim window)
    integer, parameter :: max_obs = 280000       ! max number of obs read by subroutine (expecting < 6 hr assim window)

    integer :: idate, iret, ireadmg, ireadsb

    character(8) :: subset

    ! --------------------
    !
    ! variables for obs mask read

    integer(kind=1), dimension(:,:), allocatable :: mask_data
    
    real           :: mask_ll_lon, mask_ll_lat, mask_dlon, mask_dlat
    
    integer        :: ncid, ierr 
    integer        :: mask_N_lon, mask_N_lat, mask_lon_ind, mask_lat_ind
    integer        :: lon_dimid, lat_dimid
    integer        :: mask_varid, ll_lon_varid, ll_lat_varid, dlon_varid, dlat_varid
    
    character(300) :: mask_filename

    logical        :: file_exists

    ! --------------------

    character(200), dimension(2*N_fnames_max)   :: fname_list  ! max 2 days of files

    real,      dimension(:),     allocatable    :: tmp1_obs, tmp1_lat, tmp1_lon
    real*8,    dimension(:),     allocatable    :: tmp1_jtime
    real*8,    dimension(:,:),   allocatable    :: tmp_data

    real,      dimension(:),     pointer        :: tmp_obs,  tmp_lat,  tmp_lon
    real*8,    dimension(:),     pointer        :: tmp_jtime

    integer,   dimension(:),     pointer        :: tmp_tile_num

    integer,   dimension(N_catf)                :: N_obs_in_tile    

    character(len=*),  parameter :: Iam = 'read_obs_sm_ASCAT_EUMET'
    character(len=400)           :: err_msg

    ! -------------------------------------------------------------------
    
    nullify( tmp_obs, tmp_lat, tmp_lon, tmp_tile_num, tmp_jtime )    
    
    ! ---------------

    ! initialize
    
    found_obs = .false.
    
    ! determine operating time range of sensor

    if     (trim(this_obs_param%descr) == 'ASCAT_META_SM') then
       date_time_obs_beg = date_time_type(2007, 6, 1, 1,31, 0,-9999,-9999)
       date_time_obs_end = date_time_type(2021,11,15, 9, 0, 0,-9999,-9999)
    elseif (trim(this_obs_param%descr) == 'ASCAT_METB_SM') then
       date_time_obs_beg = date_time_type(2013, 4,24, 8, 0, 0,-9999,-9999)
       date_time_obs_end = date_time_type(2100, 1, 1, 0, 0, 0,-9999,-9999)
    elseif (trim(this_obs_param%descr) == 'ASCAT_METC_SM') then
       date_time_obs_beg = date_time_type(2019,11,25,12, 0, 0,-9999,-9999)
       date_time_obs_end = date_time_type(2100, 1, 1, 0, 0, 0,-9999,-9999)
    else
       err_msg = 'Unknown obs_param%descr: ' // trim(this_obs_param%descr)
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if
    
    ! return if date_time falls outside operating time range
    
    if ( datetime_lt_refdatetime(date_time,         date_time_obs_beg) .or.                &
         datetime_lt_refdatetime(date_time_obs_end, date_time)              )  return
    
    ! ---------------
    
    ! find files that are within half-open interval 
    !   (date_time-dtstep_assim/2,date_time+dtstep_assim/2]

    date_time_low = date_time    
    call augment_date_time( -(dtstep_assim/2), date_time_low)
    date_time_up = date_time    
    call augment_date_time(  (dtstep_assim/2), date_time_up)
    
    ! calculate "extra" date_time_low to catch files w/ swath start time stamps before window 
    !   but containing relevant obs
    
    date_time_low_fname = date_time_low
    call augment_date_time( -dt_ASCAT_obsfile, date_time_low_fname)
    
    ! ----------------------------------------------------------------
    !
    ! read file with list of ASCAT file names for first day
    
    fname_of_fname_list = 'dummy'  ! make sure it is properly defined in obs_param nml

    obs_dir_hier = 1
    
    call read_obs_fnames( date_time_low_fname, this_obs_param,                              &
         fname_of_fname_list, N_fnames_max,                                                 &
         N_fnames, fname_list(1:N_fnames_max), obs_dir_hier )
    
    ! if needed, read file with list of ASCAT file names for second day and add
    !   file names into "fname_list"
    
    if (date_time_low_fname%day /= date_time_up%day) then
       
       call read_obs_fnames( date_time_up, this_obs_param,                                  &
            fname_of_fname_list, N_fnames_max,                                              &
            N_fnames_tmp, fname_list((N_fnames+1):(N_fnames+N_fnames_max)), obs_dir_hier )
       
       N_fnames = N_fnames + N_fnames_tmp
       
    end if
    
    tmpfnames = fname_list(1:N_fnames)
    
    ! ----------------------------------------------------------------
    !
    ! find files that have obs within assimilation window
    
    N_tmp = 0   
    
    do kk = 1,N_fnames
       
       tmpfname = fname_list(kk)
       
       ! Are we in the required assimilation window?
       !
       ! NOTE: EUMETSAT changed the file name template sometime in 2023 or 2024.  
       !       There was no change to the file contents.
       !       Files from the original download (through data day ~1 Jun 2023) have 
       !       the original file name template ("M0[X]-ASCA..."), more recently downloaded 
       !       files have the revised template ("W_XX-EUMETSAT...").  
       !       This reader accommodates both templates:
       !
       ! e.g. Y2019/M07/M01-ASCA-ASCSMO02-NA-5.0-20190702075700.000000000Z-20190702084627-1350204.bfr
       !      Y2024/M02/W_XX-EUMETSAT-Darmstadt,SOUNDING+SATELLITE,METOPC+ASCAT_C_EUMR_20240229095700_27567_eps_o_250_ssm_l2.bin
       !
       !      123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890 
       !               1         2         3         4         5         6         7         8         9         10        11        12
       
       ! check if tmpfname contains "ASCA-ASCSMO02" or "W_XX-EUMETSAT", error if neither
       
       if (index(tmpfname, "ASCA-ASCSMO02") /= 0) then
          str_date_time = tmpfname(36:49)
       else if (index(tmpfname, "W_XX-EUMETSAT") /= 0) then
          str_date_time = tmpfname(74:87)
       else
          err_msg = 'Unknown ASCAT observation file name format'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       end if
       
       ! check if str_date_time only contains numeric characters
       
       do ii = 1, len(trim(str_date_time))
          if (ichar(str_date_time(ii:ii)) < ichar('0') .or. ichar(str_date_time(ii:ii)) > ichar('9')) then
             err_msg = 'Date-time string parsed from ASCAT sm obs file name contains non-numeric characters'
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          end if
       end do
   
       read(str_date_time( 1: 4), *) date_time_tmp%year
       read(str_date_time( 5: 6), *) date_time_tmp%month
       read(str_date_time( 7: 8), *) date_time_tmp%day
       read(str_date_time( 9:10), *) date_time_tmp%hour
       read(str_date_time(11:12), *) date_time_tmp%min
       read(str_date_time(13:14), *) date_time_tmp%sec

       ! check if year, month, and day are valid
       
       if ( date_time_tmp%year  < 2007 .or. date_time_tmp%year  > 2100 .or.                     &
            date_time_tmp%month <    1 .or. date_time_tmp%month >   12 .or.                     &
            date_time_tmp%day   <    1 .or. date_time_tmp%day   >   31                ) then
          err_msg = 'Could not parse valid date-time string from ASCAT obs file name'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       end if
       
       if ( datetime_lt_refdatetime( date_time_low_fname, date_time_tmp ) .and.          &
            datetime_le_refdatetime( date_time_tmp,       date_time_up  )       ) then 

          N_tmp = N_tmp + 1

          tmpfnames(N_tmp) = trim(this_obs_param%path) // '/' // trim(tmpfname)
          
       end if
       
    end do
    
    fnames  = tmpfnames(1:N_tmp)
    N_files = N_tmp
    
    ! ----------------------------------------------------------------
    !
    ! loop through files and read obs + metadata into tmp_data
    
    if (N_files>0) then

       ! read and process data if files are found

       allocate(tmp1_lon(  max_rec   ))
       allocate(tmp1_lat(  max_rec   ))
       allocate(tmp1_obs(  max_rec   ))
       allocate(tmp1_jtime(max_rec   ))
       
       allocate(tmp_data(  max_obs,14))
       
       N_obs = 0
       
       do kk = 1,N_files
          
          ! open bufr file
          
          call closbf(lnbufr)  ! if a file with unit number lnbufr is open in (or "linked" with) BUFR, close it
          open(lnbufr, file=trim(fnames(kk)), action='read', form='unformatted')
          call openbf(lnbufr, 'SEC3', lnbufr) 
          call mtinfo( trim(this_obs_param%path) // '/BUFR_mastertable/', lnbufr+1, lnbufr+2)
          call datelen(10)     ! select date/time format with 4-digit year (YYYYMMDDHH) 
          
          msg_report: do while( ireadmg(lnbufr,subset,idate) == 0 )
             
             loop_report: do while( ireadsb(lnbufr) == 0 )
                
                ! columns of tmp_data:                  1    2    3    4    5    6    7    8    9    10   11   12   13    14

                call ufbint(lnbufr,tmp_vdata,14,1,iret,'YEAR MNTH DAYS HOUR MINU SECO SSOM SMPF SMCF ALFR TPCX IWFR CLATH CLONH')

                N_obs = N_obs + 1

                if (N_obs > max_obs) then
                  err_msg = 'Attempting to read too many obs - how long is your assimilation window?'
                  call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
                end if

                tmp_data(N_obs,:) = tmp_vdata
                
             end do loop_report
          end do msg_report
          
          call closbf(lnbufr)
          close(lnbufr)
          
       end do ! end file loop

       ! ----------------------------------------------------------------
       !
       ! read mask file for ASCAT obs (netcdf format, regular lat/lon grid)

       mask_filename = trim(this_obs_param%maskpath) // '/' // trim(this_obs_param%maskname)
    
       if (logit) write (logunit,'(400A)') '  reading mask for ASCAT obs from ', trim(mask_filename)
         
       ! check if file exists
         
       inquire(file=mask_filename, exist=file_exists)
        
       if (.not. file_exists) then
          err_msg = 'Mask file for ASCAT obs not found!'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       end if

       ! open netCDF mask file
       ierr = nf90_open(mask_filename, nf90_nowrite, ncid)

       ! get variable IDs
       ierr = nf90_inq_varid(ncid, 'mask',   mask_varid)
       ierr = nf90_inq_varid(ncid, 'll_lon', ll_lon_varid)
       ierr = nf90_inq_varid(ncid, 'll_lat', ll_lat_varid)
       ierr = nf90_inq_varid(ncid, 'd_lon',  dlon_varid)
       ierr = nf90_inq_varid(ncid, 'd_lat',  dlat_varid)
       
       ! get variable dimension IDs
       ierr = nf90_inq_dimid(ncid, 'lon',    lon_dimid)
       ierr = nf90_inq_dimid(ncid, 'lat',    lat_dimid)
       
       ! get dimension size
       ierr = nf90_inquire_dimension(ncid, lon_dimid, len=mask_N_lon)
       ierr = nf90_inquire_dimension(ncid, lat_dimid, len=mask_N_lat)

       ! read grid parameters
       ierr = nf90_get_var(ncid, ll_lon_varid, mask_ll_lon)
       ierr = nf90_get_var(ncid, ll_lat_varid, mask_ll_lat)
       ierr = nf90_get_var(ncid, dlon_varid,   mask_dlon)
       ierr = nf90_get_var(ncid, dlat_varid,   mask_dlat)
     
       ! allocate memory for mask
       allocate(mask_data(mask_N_lon, mask_N_lat))               ! note: lon-by-lat
     
       ! read mask
       ierr = nf90_get_var(ncid, mask_varid, mask_data)
       
       ! close netCDF mask file
       ierr = nf90_close(ncid)

       ! ----------------------------------------------------------------
       !
       ! select obs within assimilation window and from desired orbit direction; apply basic QC based on obs info
       
       N_tmp = 0 
       
       do kk = 1,N_obs
          
          date_time_tmp%year  = int(tmp_data(kk, 1))
          date_time_tmp%month = int(tmp_data(kk, 2))
          date_time_tmp%day   = int(tmp_data(kk, 3))
          date_time_tmp%hour  = int(tmp_data(kk, 4))
          date_time_tmp%min   = int(tmp_data(kk, 5))
          date_time_tmp%sec   = int(tmp_data(kk, 6))
          
          ! skip if record outside of current assim window
          if ( datetime_lt_refdatetime( date_time_tmp, date_time_low ) .or.              &   ! obs is before start of assim window *or*
               datetime_le_refdatetime( date_time_up,  date_time_tmp )         ) cycle       ! obs is after  end   of assim window
          
          ! skip if record contains invalid soil moisture value
          if ( tmp_data(kk, 7) > 100. .or. tmp_data(kk, 7) < 0. ) cycle
          
          ! to distinguish orbit directions, must read "DOMO" from BUFR file
          !
          !   180 <= DOMO <  270 : descending
          !   270 <  DOMO <= 360 : ascending
          !
          ! if (index(this_obs_param%descr,'_A') /=0 .and. (tmp_data(kk, 8) < 270 .or. tmp_data(kk, 8) >  360)) cycle
          ! if (index(this_obs_param%descr,'_D') /=0 .and. (tmp_data(kk, 8) < 180 .or. tmp_data(kk, 8) >= 270)) cycle
          
          ! skip if processing flag is set
          if(int(tmp_data(kk, 8)) /= 0) cycle
          
          ! skip if correction flag is set ("good" values are 0 and 4)
          if (.not. ( (int(tmp_data(kk, 9)) == 0) .or. (int(tmp_data(kk, 9)) == 4)) ) cycle
          
          ! skip if land fraction is missing or < 0.9
          if(tmp_data(kk, 10) > 1. .or. tmp_data(kk, 10) < 0.9 ) cycle
          
          ! skip if topographic complexity > 10%
          if(tmp_data(kk, 11) > 10.) cycle
          
          ! skip if inundation and wetland fraction > 10%
          if(tmp_data(kk, 12) > 10.) cycle
          
          ! find lat/lon indices of ASCAT mask for this observation lat/lon
          mask_lat_ind = max( min( ceiling((tmp_data(kk, 13) - mask_ll_lat)/mask_dlat), mask_N_lat ), 1)
          mask_lon_ind = max( min( ceiling((tmp_data(kk, 14) - mask_ll_lon)/mask_dlon), mask_N_lon ), 1)

          ! skip if masked
          if (mask_data( mask_lon_ind, mask_lat_ind ) /= 0) cycle                     ! note: lon-by-lat
          
          N_tmp = N_tmp + 1  ! passed all QC

          if (N_tmp > max_rec) then
            err_msg = 'Too many obs have passed QC - how long is your assimilation window?'
            call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          end if
         
          tmp1_jtime(N_tmp) = datetime_to_J2000seconds( date_time_tmp, J2000_epoch_id )
          
          tmp1_lat(  N_tmp) = tmp_data(kk, 13)            
          tmp1_lon(  N_tmp) = tmp_data(kk, 14)

          tmp1_obs(  N_tmp) = tmp_data(kk,  7)/100.  ! change units from percent (0-100) to fraction (0-1)
          
       end do

       if (logit) then
          
          write (logunit,*) 'read_obs_sm_ASCAT_EUMET: read ', N_tmp, ' at date_time = ', date_time, ' from:'
          do ii=1,N_files
             write (logunit,*) trim(fnames(ii))
          end do
          write (logunit,*) '----------'
          write (logunit,*) 'max(obs)=',maxval(tmp1_obs(1:N_tmp)), ',  min(obs)=',minval(tmp1_obs(1:N_tmp)), &
               ',  avg(obs)=',sum(tmp1_obs(1:N_tmp))/N_tmp
          
       end if
       
       deallocate(fnames)

       ! copy "good" obs with lat/lon/time into tmp_* (pointers)

       allocate(tmp_jtime(N_tmp))    
       allocate(tmp_lon(  N_tmp))
       allocate(tmp_lat(  N_tmp))
       allocate(tmp_obs(  N_tmp))

       tmp_jtime = tmp1_jtime(1:N_tmp)
       tmp_lon   = tmp1_lon(  1:N_tmp)
       tmp_lat   = tmp1_lat(  1:N_tmp)
       tmp_obs   = tmp1_obs(  1:N_tmp)
   
       deallocate(tmp1_jtime)
       deallocate(tmp1_lon)
       deallocate(tmp1_lat)
       deallocate(tmp1_obs)
       deallocate(tmp_data)
       deallocate(mask_data)
       
    else
       
       N_tmp = 0
       
    end if
    
    ! ----------------------------------------------------------------
    !
    ! 2.) for each observation
    !     a) determine grid cell that contains lat/lon
    !     b) determine tile within grid cell that contains lat/lon

    if (N_tmp>0) then
       
       allocate(tmp_tile_num(N_tmp))
       
       call get_tile_num_for_obs(N_catf, tile_coord_f,               &
            obs2tile_grid_f, tile_grid_g_ESMF,                       &
            N_tile_in_cell_ij, tile_num_in_cell_ij,                  &
            N_tmp, tmp_lat, tmp_lon,                                 &
            this_obs_param,                                          &
            tmp_tile_num )
       
       
       ! ----------------------------------------------------------------
       !
       ! 3.) compute super-obs for each tile from all obs w/in that tile
       !     (also eliminate observations that are not in domain)
       
       ASCAT_sm   = 0.
       ASCAT_lon  = 0.
       ASCAT_lat  = 0.
       ASCAT_time = 0.0D0
       
       N_obs_in_tile = 0
       
       do ii=1,N_tmp
          
          ind = tmp_tile_num(ii)   ! 1<=tmp_tile_num<=N_catf (unless nodata)
          
          if (ind>0) then         ! this step eliminates obs outside domain
             
             ASCAT_sm(  ind) = ASCAT_sm(  ind) + tmp_obs(  ii)
             ASCAT_lon( ind) = ASCAT_lon( ind) + tmp_lon(  ii)
             ASCAT_lat( ind) = ASCAT_lat( ind) + tmp_lat(  ii)
             ASCAT_time(ind) = ASCAT_time(ind) + tmp_jtime(ii)
             
             N_obs_in_tile(ind) = N_obs_in_tile(ind) + 1
             
          end if
          
       end do

       ! normalize and set obs error std-dev

       do ii=1,N_catf
          
          ! set observation error standard deviation 
         
          ASCAT_sm_std(ii) = this_obs_param%errstd/100.    ! change units from percent (0-100) to fraction (0-1)

          ! normalize

          if (N_obs_in_tile(ii)>1) then
             
             ASCAT_sm(    ii) = ASCAT_sm(  ii)/real(N_obs_in_tile(ii))
             ASCAT_lon(   ii) = ASCAT_lon( ii)/real(N_obs_in_tile(ii))
             ASCAT_lat(   ii) = ASCAT_lat( ii)/real(N_obs_in_tile(ii))
             ASCAT_time(  ii) = ASCAT_time(ii)/real(N_obs_in_tile(ii),kind(0.0D0))
             
          elseif (N_obs_in_tile(ii)==0) then
             
             ASCAT_sm(    ii) = this_obs_param%nodata
             ASCAT_lon(   ii) = this_obs_param%nodata
             ASCAT_lat(   ii) = this_obs_param%nodata
             ASCAT_time(  ii) = real(this_obs_param%nodata,kind(0.0D0))
             ASCAT_sm_std(ii) = this_obs_param%nodata
             
          else
             
             ! nothing to do if N_obs_in_tile(ii)==1 (and assuming N_obs_in_tile is never negative)
             
          end if
          
       end do
       
       ! clean up
       
       if (associated(tmp_tile_num)) deallocate(tmp_tile_num)
       
       if (any(N_obs_in_tile>0)) then
        
          found_obs = .true.
          
       else 
          
          found_obs = .false.
          
       end if
       
    end if
    
    ! clean up
    
    if (associated(tmp_obs))      deallocate(tmp_obs)
    if (associated(tmp_lon))      deallocate(tmp_lon)
    if (associated(tmp_lat))      deallocate(tmp_lat)
    if (associated(tmp_jtime))    deallocate(tmp_jtime)
    
  end subroutine read_obs_sm_ASCAT_EUMET

  ! ****************************************************************************

  subroutine read_obs_sm_ASCAT_HSAF(                                          &
       date_time, dtstep_assim, N_catf, tile_coord_f,                         &
       obs2tile_grid_f, tile_grid_g_ESMF,                                     &
       N_tile_in_cell_ij, tile_num_in_cell_ij,                                &
       this_obs_param, write_obslog,                                          &
       found_obs, ASCAT_sm, ASCAT_sm_std, ASCAT_lon, ASCAT_lat, ASCAT_time )

    ! Read H SAF ASCAT SSM CDR (H121) and ICDR (H139) from netCDF swath files.
    !
    ! Files are 1-hour granules on the 12.5 km Fibonacci grid, one per orbit
    ! segment, per satellite.  The creation timestamp embedded in each filename
    ! is unpredictable so obs file names are supplied via daily flist files,
    ! one per satellite per day, listing the bare filenames for that day.
    !
    ! Satellite species (this_obs_param%descr):
    !   ASCAT_HSAF_META_SM  MetOp-A  2007-01-01 - 2021-11-15  (H121 CDR)
    !   ASCAT_HSAF_METB_SM  MetOp-B  2013-06-01 - ongoing     (H121 then H139)
    !   ASCAT_HSAF_METC_SM  MetOp-C  2019-04-01 - ongoing     (H121 then H139)
    !
    ! QC applied (no external mask file needed):
    !   surface_flag bit 0x01 set         -> open water         -> reject
    !   processing_flag bits 0x01|0x02    -> bad model/sigma0   -> reject
    !   wetland_fraction                  >= thr_wetland (10%)  -> reject
    !   topographic_complexity            >= thr_topo    (10%)  -> reject
    !   subsurface_scattering_probability >= thr_subsfc  ( 5%)  -> reject (new w.r.t. "EUMETSAT" product)
    !   surface_soil_moisture_sensitivity <= thr_sens   (1 dB)  -> reject (new w.r.t. "EUMETSAT" product)
    !   backscatter40_flag bit 4 (noise_out_of_limits)          -> reject (new w.r.t. "EUMETSAT" product)
    !
    ! SM output is degree of saturation as a fraction [0,1].
    !
    ! Thinning: after the QC-passing obs of the assimilation window are averaged
    ! into tile super-obs, the tile super-obs are visited in order of latitude,
    ! and a tile super-obs is dropped if it is closer than thin_dist_km (25 km,
    ! ~resolution of the product) to a tile super-obs kept earlier (see
    ! subroutine thin_min_dist).
    !
    ! References: Hahn et al. 2026, doi:10.5194/essd-18-4393-2026
    !             https://hsaf.meteoam.it/
    !
    ! A. Fox, reichle, Jun 2026
    ! amfox, 5 Nov 2026 - added obslog output
    !
    ! --------------------------------------------------------------------

    use netcdf
    implicit none

    ! inputs:

    type(date_time_type), intent(in) :: date_time

    integer, intent(in) :: dtstep_assim, N_catf

    type(tile_coord_type), dimension(:), pointer :: tile_coord_f  ! input

    type(grid_def_type), intent(in) :: obs2tile_grid_f

    type(ESMF_Grid),     intent(in) :: tile_grid_g_ESMF   ! needed for obs-to-tile mapping in cube-sphere tile space
    
    integer, dimension(obs2tile_grid_f%N_lon,obs2tile_grid_f%N_lat), intent(in) :: &
         N_tile_in_cell_ij

    integer, dimension(:,:,:), pointer :: tile_num_in_cell_ij   ! input

    type(obs_param_type), intent(in) :: this_obs_param

    logical, intent(in) :: write_obslog

    ! outputs:

    logical, intent(out)                    :: found_obs

    real,    intent(out), dimension(N_catf) :: ASCAT_sm               ! degree of saturation (sfds) [fraction 0-1]
    real,    intent(out), dimension(N_catf) :: ASCAT_sm_std           ! sfds obs error std          [fraction 0-1]
    real,    intent(out), dimension(N_catf) :: ASCAT_lon, ASCAT_lat
    real*8,  intent(out), dimension(N_catf) :: ASCAT_time             ! J2000 seconds

    ! ---------------

    ! H121/H139 files are 1-hour granules.  Extra look-back catches files
    ! whose sensing start precedes the window but whose obs extend into it.

    integer,      parameter :: dt_ASCAT_obsfile = 3600                ! seconds (1-hour files)
    integer,      parameter :: N_fnames_max     = 24                  ! max obs files per daily flist
    integer,      parameter :: max_obs_per_file = 300000              ! max obs per 1-hr granule (H121 ~200k)
    character(4), parameter :: J2000_epoch_id   = 'TT12'              ! see date_time_util.F90

    ! Offset from Unix epoch (1970-01-01 00:00:00 UTC) to J2000 TT12 epoch (2000-01-01 12:00:00 TT) in seconds:
    !   30 years = 10957 days (leap years 1972,76,80,84,88,92,96); +0.5 day for 12z;
    !   TT leads UTC by ~64.184 s at J2000.

    real*8,       parameter :: unix_to_J2000_s = 10957.5d0 * 86400.0d0 + 64.184d0

    ! QC thresholds [percent]
    ! snow and frozen soil are screened by qc_model_based_for_sat_sfmc using model state

    real,         parameter :: thr_wetland = 10.                      ! [%]
    real,         parameter :: thr_topo    = 10.                      ! [%]
    real,         parameter :: thr_subsfc  =  5.                      ! [%]
    real,         parameter :: thr_sens    =  1.0                     ! [dB] reject if SSM sensitivity <= 1 dB

    integer(1),   parameter :: bsflag_bad_bits = 4_1                  ! noise_out_of_limits

    ! thinning: minimum distance between tile super-obs (~resolution of the product)

    real,         parameter :: thin_dist_km = 25.                     ! [km]

    ! netCDF variable scale factors (as declared in files)

    real*8,       parameter :: latlon_scale = 1.0d-6                  ! lat/lon stored as int * 1e-6
    real,         parameter :: ssm_scale    = 0.01                    ! SSM stored as short * 0.01 -> %
    real*8,       parameter :: sens_scale   = 1.0d-7                  ! sensitivity stored as int * 1e-7 -> dB

    ! ---------------

    type(date_time_type) :: date_time_obs_beg, date_time_obs_end
    type(date_time_type) :: date_time_low, date_time_up, date_time_low_fname

    character( 14) :: str_start_time
    character( 80) :: fname_of_fname_list
    character(300) :: tmpfname

    character( 12) :: tmpstr12
    character( 16) :: YYYYMMDD_HHMMSSz
    character( 80) :: tmpstr80

    integer :: ii, ind, kk, N_fnames, N_fnames_tmp, N_tmp, N_files, n_fn, N_valid, N_obs_file
    integer :: N_kept

    character(200), dimension(2*N_fnames_max) :: fname_list           ! max 2 days of files
    character(300), dimension(2*N_fnames_max) :: tmpfnames            ! max 2 days of files

    integer,        dimension(2*N_fnames_max) :: N_obs_kept

    character(300), allocatable               :: fnames(:)

    real*8 :: J2000_low, J2000_up, obs_j2000

    logical :: file_exists

    ! netCDF handles
    integer :: ncid, ierr, obs_dimid
    integer :: lat_varid, lon_varid, time_varid, ssm_varid
    integer :: sflag_varid, pflag_varid, bsflag_varid
    integer :: wetland_varid, topo_varid, subsfc_varid, sens_varid

    ! per-file arrays allocated to actual obs dimension size
    integer,    allocatable :: lat_raw(:), lon_raw(:)
    real(REAL64), allocatable :: time_raw(:)
    integer(2), allocatable :: ssm_raw(:)
    integer(1), allocatable :: sflag_raw(:)    ! surface_flag                      (NC_UBYTE  -> int8)
    integer(1), allocatable :: pflag_raw(:)    ! processing_flag                   (NC_UBYTE  -> int8)
    integer(1), allocatable :: bsflag_raw(:)   ! backscatter40_flag                (NC_UBYTE)
    integer(1), allocatable :: wetland_raw(:)  ! wetland_fraction                  (NC_BYTE)
    integer(1), allocatable :: topo_raw(:)     ! topographic_complexity            (NC_BYTE)
    integer(1), allocatable :: subsfc_raw(:)   ! subsurface_scattering_probability (NC_BYTE)
    integer,    allocatable :: sens_raw(:)     ! surface_soil_moisture_sensitivity (NC_INT)

    ! valid-obs scratch arrays (max one file at a time)
    real,       allocatable :: tmp1_lat(:), tmp1_lon(:), tmp1_obs(:)
    real*8,     allocatable :: tmp1_jtime(:)

    ! pointers for get_tile_num_for_obs
    real,    dimension(:), pointer :: tmp_lat, tmp_lon
    real*8,  dimension(:), pointer :: tmp_jtime
    integer, dimension(:), pointer :: tmp_tile_num

    ! tile accumulation across all files
    integer, dimension(N_catf)     :: N_obs_in_tile

    ! optional thinning of tile obs
    integer,    allocatable :: ind_tile(:), indx(:)
    real,       allocatable :: tile_lat(:), tile_lon(:)
    logical,    allocatable :: keep_tile(:)

    character(len=*),  parameter   :: Iam = 'read_obs_sm_ASCAT_HSAF'
    character(len=400)             :: err_msg

    ! -------------------------------------------------------------------

    nullify( tmp_lat, tmp_lon, tmp_jtime, tmp_tile_num )

    found_obs = .false.

    ! satellite operating periods (Hahn et al. 2026, Table 2)

    if     (trim(this_obs_param%descr) == 'ASCAT_HSAF_META_SM') then
       date_time_obs_beg = date_time_type(2007, 1, 1, 0, 0, 0,-9999,-9999)
       date_time_obs_end = date_time_type(2021,11,15,23,59,59,-9999,-9999)
    elseif (trim(this_obs_param%descr) == 'ASCAT_HSAF_METB_SM') then
       date_time_obs_beg = date_time_type(2013, 6, 1, 0, 0, 0,-9999,-9999)
       date_time_obs_end = date_time_type(2100, 1, 1, 0, 0, 0,-9999,-9999)
    elseif (trim(this_obs_param%descr) == 'ASCAT_HSAF_METC_SM') then
       date_time_obs_beg = date_time_type(2019, 4, 1, 0, 0, 0,-9999,-9999)
       date_time_obs_end = date_time_type(2100, 1, 1, 0, 0, 0,-9999,-9999)
    else
       err_msg = 'Unknown obs_param%descr: ' // trim(this_obs_param%descr)
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    ! return if date_time falls outside operating time range

    if ( datetime_lt_refdatetime(date_time,         date_time_obs_beg) .or.  &
         datetime_lt_refdatetime(date_time_obs_end, date_time)              ) return

    ! ----------------------------------------------------------------

    ! assimilation window half-open interval (date_time_low, date_time_up]

    date_time_low = date_time
    call augment_date_time( -(dtstep_assim/2), date_time_low)
    date_time_up  = date_time
    call augment_date_time(  (dtstep_assim/2), date_time_up)

    ! extended look-back to catch files whose sensing start precedes the window

    date_time_low_fname = date_time_low
    call augment_date_time( -dt_ASCAT_obsfile, date_time_low_fname)

    ! window bounds in J2000 for per-obs time filtering

    J2000_low = datetime_to_J2000seconds(date_time_low, J2000_epoch_id)
    J2000_up  = datetime_to_J2000seconds(date_time_up,  J2000_epoch_id)

    ! ----------------------------------------------------------------
    !
    ! read flist for current day (and previous day if window straddles midnight)

    fname_of_fname_list = 'dummy'   ! overridden by this_obs_param%flistname

    ! obs_dir_hier=1: read_obs_fnames prepends Y{YYYY}/M{MM}/ (not D{DD}/)
    !                 so data files live in monthly subdirectories, matching H SAF FTP layout

    call read_obs_fnames( date_time_low_fname, this_obs_param,               &
         fname_of_fname_list, N_fnames_max,                                  &
         N_fnames, fname_list(1:N_fnames_max), obs_dir_hier=1 )

    if (date_time_low_fname%day /= date_time_up%day) then

       call read_obs_fnames( date_time_up, this_obs_param,                   &
            fname_of_fname_list, N_fnames_max,                               &
            N_fnames_tmp, fname_list((N_fnames+1):(N_fnames+N_fnames_max)),  &
            obs_dir_hier=1 )

       N_fnames = N_fnames + N_fnames_tmp

    end if

    ! ----------------------------------------------------------------
    !
    ! filter flist to files whose sensing start falls within the look-back window.
    !
    ! H SAF filename structure (bare name, without path):
    !   W_IT-HSAF-ROME,SAT,SSM-ASCAT-METOP{A|B|C}-12.5km-H{121|139}_C_LIIB_{creation14}_{start14}_{end14}____.nc
    !
    ! read_obs_fnames prepends Y{YYYY}/M{MM}/ to the bare name.
    ! The sensing start ({start14} = YYYYMMDDHHMMSS) is always at a fixed
    ! offset from the END of the returned string, regardless of path prefix length:
    !   fname_list(kk)(n-35:n-22)  where n = len_trim(fname_list(kk))

    N_tmp = 0

    do kk = 1, N_fnames

       tmpfname = fname_list(kk)
       n_fn     = len_trim(tmpfname)

       str_start_time = tmpfname(n_fn-35:n_fn-22)

       ! sanity check: all numeric
       do ii = 1, 14
          if (ichar(str_start_time(ii:ii)) < ichar('0') .or. &
              ichar(str_start_time(ii:ii)) > ichar('9')      ) then
             err_msg = 'Non-numeric sensing start parsed from H SAF filename: ' // trim(tmpfname)
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          end if
       end do

       ! parse sensing start into date_time_type for window comparison

       read(str_start_time( 1: 4), *) date_time_obs_beg%year
       read(str_start_time( 5: 6), *) date_time_obs_beg%month
       read(str_start_time( 7: 8), *) date_time_obs_beg%day
       read(str_start_time( 9:10), *) date_time_obs_beg%hour
       read(str_start_time(11:12), *) date_time_obs_beg%min
       read(str_start_time(13:14), *) date_time_obs_beg%sec

       if ( datetime_lt_refdatetime( date_time_low_fname, date_time_obs_beg ) .and. &
            datetime_le_refdatetime( date_time_obs_beg,   date_time_up      )       ) then

          N_tmp = N_tmp + 1
          tmpfnames(N_tmp) = trim(this_obs_param%path) // '/' // trim(tmpfname)

       end if

    end do

    fnames  = tmpfnames(1:N_tmp)
    N_files = N_tmp

    ! ----------------------------------------------------------------
    !
    ! initialise tile accumulators

    ASCAT_sm      = 0.
    ASCAT_lon     = 0.
    ASCAT_lat     = 0.
    ASCAT_time    = 0.0D0
    N_obs_in_tile = 0
    N_obs_kept    = 0

    ! scratch arrays for valid obs from one file at a time

    allocate(tmp1_lat(  max_obs_per_file))
    allocate(tmp1_lon(  max_obs_per_file))
    allocate(tmp1_obs(  max_obs_per_file))
    allocate(tmp1_jtime(max_obs_per_file))

    ! ----------------------------------------------------------------
    !
    ! loop over files

    do kk = 1, N_files

       inquire(file=trim(fnames(kk)), exist=file_exists)
       if (.not. file_exists) then
          err_msg = 'H SAF ASCAT obs file not found: ' // trim(fnames(kk))
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       end if

       if (logit) write(logunit,'(400A)') 'Reading H SAF ASCAT SM data from file: ', trim(fnames(kk))

       ! open netCDF file (CYGNSS-style)

       ierr = nf90_open(trim(fnames(kk)), nf90_nowrite, ncid)

       ! get obs dimension size

       ierr = nf90_inq_dimid(ncid, 'obs', obs_dimid)
       ierr = nf90_inquire_dimension(ncid, obs_dimid, len=N_obs_file)

       ! get variable IDs

       ierr = nf90_inq_varid(ncid, 'latitude',                          lat_varid)
       ierr = nf90_inq_varid(ncid, 'longitude',                         lon_varid)
       ierr = nf90_inq_varid(ncid, 'time',                              time_varid)
       ierr = nf90_inq_varid(ncid, 'surface_soil_moisture',             ssm_varid)
       ierr = nf90_inq_varid(ncid, 'surface_flag',                      sflag_varid)
       ierr = nf90_inq_varid(ncid, 'processing_flag',                   pflag_varid)
       ierr = nf90_inq_varid(ncid, 'backscatter40_flag',                bsflag_varid)
       ierr = nf90_inq_varid(ncid, 'wetland_fraction',                  wetland_varid)
       ierr = nf90_inq_varid(ncid, 'topographic_complexity',            topo_varid)
       ierr = nf90_inq_varid(ncid, 'subsurface_scattering_probability', subsfc_varid)
       ierr = nf90_inq_varid(ncid, 'surface_soil_moisture_sensitivity', sens_varid)

       ! allocate per-file arrays

       allocate(lat_raw(    N_obs_file))
       allocate(lon_raw(    N_obs_file))
       allocate(time_raw(   N_obs_file))
       allocate(ssm_raw(    N_obs_file))
       allocate(sflag_raw(  N_obs_file))
       allocate(pflag_raw(  N_obs_file))
       allocate(bsflag_raw( N_obs_file))
       allocate(wetland_raw(N_obs_file))
       allocate(topo_raw(   N_obs_file))
       allocate(subsfc_raw( N_obs_file))
       allocate(sens_raw(   N_obs_file))

       ! read variables (raw packed values; scale applied manually below)

       ierr = nf90_get_var(ncid, lat_varid,    lat_raw)
       ierr = nf90_get_var(ncid, lon_varid,    lon_raw)
       ierr = nf90_get_var(ncid, time_varid,   time_raw)
       ierr = nf90_get_var(ncid, ssm_varid,    ssm_raw)
       ierr = nf90_get_var(ncid, sflag_varid,  sflag_raw)
       ierr = nf90_get_var(ncid, pflag_varid,  pflag_raw)
       ierr = nf90_get_var(ncid, bsflag_varid, bsflag_raw)
       ierr = nf90_get_var(ncid, wetland_varid,wetland_raw)
       ierr = nf90_get_var(ncid, topo_varid,   topo_raw)
       ierr = nf90_get_var(ncid, subsfc_varid, subsfc_raw)
       ierr = nf90_get_var(ncid, sens_varid,   sens_raw)

       ierr = nf90_close(ncid)

       ! ----------------------------------------------------------------
       !
       ! filter obs: time window + QC
       !
       ! Flag variables are NC_UBYTE stored as int8 in Fortran.  Using IAND on
       ! int8 operands gives correct bitmask results because the bit patterns are
       ! preserved; the fill value (255 -> -1 in int8) has all bits set and is
       ! rejected by every QC check.
       !
       ! Probability variables are NC_BYTE or NC_UBYTE.  Valid range is 0-100;
       ! fill (-128) reads as a negative signed byte.  Wetland and topo fill
       ! means no database coverage (unknown -> reject).  Subsfc fill means
       ! no subsurface scattering in this region (safe -> accept).
       !
       ! SSM is NC_SHORT; fill = -32768; valid 0-10000 (= 0-100% after *0.01).

       N_valid = 0

       do ii = 1, N_obs_file             ! loop through obs in file

          ! skip if SSM is fill or out of valid range
          if (ssm_raw(ii) < 0_2 .or. ssm_raw(ii) > 10000_2) cycle

          ! obs time in J2000 seconds (time_raw is in days since 1970-01-01 UTC)
          obs_j2000 = time_raw(ii) * 86400.0d0 - unix_to_J2000_s

          ! skip if outside assimilation window (half-open: low < obs <= up)
          if (obs_j2000 <= J2000_low .or. obs_j2000 > J2000_up) cycle

          ! skip if open water (surface_flag bit 0x01)
          if (iand(sflag_raw(ii), 1_1) /= 0_1) cycle

          ! skip if model or sigma0 not usable (processing_flag bits 0x01 | 0x02)
          if (iand(pflag_raw(ii), 3_1) /= 0_1) cycle

          ! skip if backscatter at 40 deg is noisy
          if (iand(bsflag_raw(ii), bsflag_bad_bits) /= 0_1) cycle

          ! skip if wetland fraction is missing or above threshold
          if (int(wetland_raw(ii)) < 0 .or. int(wetland_raw(ii)) >= int(thr_wetland)) cycle

          ! skip if topographic complexity is missing or above threshold
          if (int(topo_raw(ii)) < 0 .or. int(topo_raw(ii)) >= int(thr_topo)) cycle

          ! fill (-128) means no subsurface scattering in this region -> safe to assimilate
          if (int(subsfc_raw(ii)) >= int(thr_subsfc)) cycle

          ! skip if sensitivity too low (or fill); fill value -2^31 * sens_scale
          ! is hugely negative and fails this test naturally
          if (real(sens_raw(ii)) * real(sens_scale) <= thr_sens) cycle

          ! passed all QC

          N_valid = N_valid + 1                         ! count obs in file that pass QC

          if (N_valid > max_obs_per_file) then
             err_msg = 'Too many obs in one H SAF file - increase max_obs_per_file'
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          end if

          tmp1_lat(  N_valid) = real(lat_raw(ii)) * real(latlon_scale)
          tmp1_lon(  N_valid) = real(lon_raw(ii)) * real(latlon_scale)
          tmp1_obs(  N_valid) = real(ssm_raw(ii)) * ssm_scale / 100.    ! % -> fraction
          tmp1_jtime(N_valid) = obs_j2000

       end do

       ! deallocate per-file arrays immediately to keep memory footprint low

       deallocate(lat_raw, lon_raw, time_raw, ssm_raw)
       deallocate(sflag_raw, pflag_raw, bsflag_raw)
       deallocate(wetland_raw, topo_raw, subsfc_raw, sens_raw)

       if (logit) write(logunit,*) trim(Iam)//': ', N_valid, ' obs passed QC from ', trim(fnames(kk))

       N_obs_kept(kk) = N_valid

       if (N_valid == 0) cycle

       ! ----------------------------------------------------------------
       !
       ! tile matching and accumulation for this file's valid obs

       allocate(tmp_lat(        N_valid))
       allocate(tmp_lon(        N_valid))
       allocate(tmp_jtime(      N_valid))
       allocate(tmp_tile_num(   N_valid))

       tmp_lat   = tmp1_lat(  1:N_valid)
       tmp_lon   = tmp1_lon(  1:N_valid)
       tmp_jtime = tmp1_jtime(1:N_valid)

       call get_tile_num_for_obs(N_catf, tile_coord_f,                    &
            obs2tile_grid_f, tile_grid_g_ESMF,                            &
            N_tile_in_cell_ij, tile_num_in_cell_ij,                       &
            N_valid, tmp_lat, tmp_lon,                                    &
            this_obs_param,                                               &
            tmp_tile_num )

       do ii = 1, N_valid

          ind = tmp_tile_num(ii)

          if (ind > 0) then

             ASCAT_sm(  ind) = ASCAT_sm(  ind) + tmp1_obs(  ii)
             ASCAT_lon( ind) = ASCAT_lon( ind) + tmp_lon(   ii)
             ASCAT_lat( ind) = ASCAT_lat( ind) + tmp_lat(   ii)
             ASCAT_time(ind) = ASCAT_time(ind) + tmp_jtime( ii)

             N_obs_in_tile(ind) = N_obs_in_tile(ind) + 1

          end if

       end do

       deallocate(tmp_lat, tmp_lon, tmp_jtime, tmp_tile_num)

    end do  ! file loop

    ! write "obslog" file

    if (write_obslog) then

       YYYYMMDD_HHMMSSz = date_time2string(date_time)

       tmpstr80 = trim(Iam) // '()'

       do kk=1,N_files

          write (tmpstr12,'(i12)') N_obs_kept(kk)

          call add_to_obslog( YYYYMMDD_HHMMSSz, this_obs_param%descr, tmpstr80, &
               tmpstr12, fnames(kk) )

       end do

    end if

    deallocate(tmp1_lat, tmp1_lon, tmp1_obs, tmp1_jtime)
    deallocate(fnames)

    ! ----------------------------------------------------------------
    !
    ! normalise tile super-obs and set obs error std-dev

    do ii = 1, N_catf

       ASCAT_sm_std(ii) = this_obs_param%errstd / 100.   ! % -> fraction

       if (N_obs_in_tile(ii) > 1) then

          ASCAT_sm(  ii) = ASCAT_sm(  ii) / real(N_obs_in_tile(ii))
          ASCAT_lon( ii) = ASCAT_lon( ii) / real(N_obs_in_tile(ii))
          ASCAT_lat( ii) = ASCAT_lat( ii) / real(N_obs_in_tile(ii))
          ASCAT_time(ii) = ASCAT_time(ii) / real(N_obs_in_tile(ii), kind(0.0D0))

       elseif (N_obs_in_tile(ii) == 0) then

          ASCAT_sm(  ii)   =      this_obs_param%nodata
          ASCAT_lon( ii)   =      this_obs_param%nodata
          ASCAT_lat( ii)   =      this_obs_param%nodata
          ASCAT_time(ii)   = real(this_obs_param%nodata, kind(0.0D0))
          ASCAT_sm_std(ii) =      this_obs_param%nodata

       end if

    end do

    ! ----------------------------------------------------------------
    !
    ! thinning of the tile super-obs: visit tile super-obs in order of latitude;
    ! drop a tile super-obs if it is closer than thin_dist_km to a tile super-obs
    ! kept earlier (see subroutine thin_min_dist)

    N_tmp = count(N_obs_in_tile > 0)

    if (N_tmp > 0) then

       allocate(ind_tile( N_tmp))
       allocate(indx(     N_tmp))
       allocate(tile_lat( N_tmp))
       allocate(tile_lon( N_tmp))
       allocate(keep_tile(N_tmp))

       ! collect tiles with obs

       kk = 0

       do ii = 1, N_catf

          if (N_obs_in_tile(ii) > 0) then

             kk = kk + 1

             ind_tile(kk) = ii
             tile_lat(kk) = ASCAT_lat(ii)
             tile_lon(kk) = ASCAT_lon(ii)

          end if

       end do

       ! order tile super-obs by latitude

       call nr_indexx( N_tmp, tile_lat, indx )

       call thin_min_dist( N_tmp, tile_lat(indx), tile_lon(indx),           &
            thin_dist_km, keep_tile, N_kept )

       ! tile super-obs that are not kept: no obs in tile

       do kk = 1, N_tmp

          if (.not. keep_tile(kk)) then

             ii = ind_tile(indx(kk))

             N_obs_in_tile(ii) = 0

             ASCAT_sm(  ii)    =      this_obs_param%nodata
             ASCAT_lon( ii)    =      this_obs_param%nodata
             ASCAT_lat( ii)    =      this_obs_param%nodata
             ASCAT_time(ii)    = real(this_obs_param%nodata, kind(0.0D0))
             ASCAT_sm_std(ii)  =      this_obs_param%nodata

          end if

       end do

       if (logit) write(logunit,*) trim(Iam)//': N tile super-obs = ', N_tmp, &
          ', N after thinning = ', N_kept

       deallocate(ind_tile, indx, tile_lat, tile_lon, keep_tile)

    end if

    if (any(N_obs_in_tile > 0)) found_obs = .true.

    if (logit) then
       write(logunit,*) trim(Iam)//': date_time = ', date_time
       if (found_obs) then
          write(logunit,*) '  max(obs)=', maxval(ASCAT_sm,  mask=(N_obs_in_tile>0)), &
               ',  min(obs)=', minval(ASCAT_sm,  mask=(N_obs_in_tile>0))
       else
          write(logunit,*) '  no obs found'
       end if
    end if

  end subroutine read_obs_sm_ASCAT_HSAF

  ! ****************************************************************************

  subroutine read_obs_sm_CYGNSS(                                                  &
       date_time, dtstep_assim, N_catf, tile_coord_f,                             &
       obs2tile_grid_f, tile_grid_g_ESMF, N_tile_in_cell_ij, tile_num_in_cell_ij, &
       this_obs_param, write_obslog,                                              &
       found_obs, CYGNSS_sm, CYGNSS_sm_std, CYGNSS_lon, CYGNSS_lat, CYGNSS_time )

    !---------------------------------------------------------------------
    ! 
    ! Routine to read CYGNSS soil moisture obs from netCDF file and apply mask.
    ! https://podaac.jpl.nasa.gov/dataset/CYGNSS_L3_SOIL_MOISTURE_V3.2   
    ! CYGNSS soil moisture obs are in volumetric units (m3 m-3) on the 
    ! 36-km EASEv2 global cylindrical grid.
    ! Obs are in files containing daily (obs_param_nml(.)%descr = CYGNSS_SM_daily) 
    ! and subdaily SM estimates (obs_param_nml(.)%descr = CYGNSS_SM_6hr). 
    ! Daily values are for 0-24z and assimilated at 12z.
    ! Subdaily values are for 6 hr time intervals, 0-6z, 6-12z, 12-18z, and 18-24z
    ! and assimilated at 3z, 9z, 15z, 21z. 
    ! Assimilation window must not be longer than 6 hours.
    ! Subroutine read_ens_upd_inputs() ensures that only daily *or* subdaily
    ! obs are assimilated.
    !
    ! A. Fox, reichle, Jan 2025 
    ! amfox, 5 Nov 2026 - added obslog output
    ! amfox, 18 Nov 2026 - shift obs lat/lon for obs-to-tile mapping on EASEv2 M09 tile space (as in read_obs_SMAP_halforbit_Tb())
    !
    ! --------------------------------------------------------------------

    use netcdf   
    implicit none

    ! inputs:

    type(date_time_type), intent(in) :: date_time

    integer, intent(in) :: dtstep_assim, N_catf

    type(tile_coord_type), dimension(:), pointer :: tile_coord_f  ! input

    type(grid_def_type), intent(in) :: obs2tile_grid_f

    type(ESMF_Grid),     intent(in) :: tile_grid_g_ESMF   ! needed for obs-to-tile mapping in cube-sphere tile space    
    
    integer, dimension(obs2tile_grid_f%N_lon,obs2tile_grid_f%N_lat), intent(in) :: &
       N_tile_in_cell_ij

    integer, dimension(:,:,:), pointer :: tile_num_in_cell_ij   ! input

    type(obs_param_type), intent(in) :: this_obs_param

    logical, intent(in) :: write_obslog

    ! outputs:

    logical, intent(out)                    :: found_obs

    real,    intent(out), dimension(N_catf) :: CYGNSS_sm              ! sm obs          [cm3 cm-3]
    real,    intent(out), dimension(N_catf) :: CYGNSS_sm_std          ! sm obs err std  [cm3 cm-3]
    real,    intent(out), dimension(N_catf) :: CYGNSS_lon, CYGNSS_lat
    real*8,  intent(out), dimension(N_catf) :: CYGNSS_time            ! J2000 seconds
    
    ! -------------------------------------------------------------------
    ! local variables:

  
    integer,           parameter :: max_obs        = 50000            ! max number of daily obs read by subroutine (assim window <= 24 hr)
    character(4),      parameter :: J2000_epoch_id = 'TT12'           ! see date_time_util.F90
    character(len=*),  parameter :: Iam = 'read_obs_sm_CYGNSS'
    real,              parameter :: tolerance = 1.0e-6                ! tolerance for floating point comparisons

    type(date_time_type) :: date_time_obs_beg, date_time_obs_end
    type(date_time_type) :: date_time_up, date_time_low

    character(400)       :: err_msg    
    character(300)       :: tmpfname, tmpname, tmpmaskname
    character(  2)       :: MM, DD, HH, MI
    character(  4)       :: YYYY

    character( 12)       :: tmpstr12
    character( 16)       :: YYYYMMDD_HHMMSSz
    character( 80)       :: tmpstr80

    integer              :: i, idx, N_obs, j, ind, ii, dt_obs, obs_hour
    integer              :: ierr, ncid
    integer              :: lon_dimid, lat_dimid, time_dimid, timeslices_dimid, startstop_dimid, lon_dimid_m, lat_dimid_m
    integer              :: sm_d_varid, sm_subd_varid, sigma_d_varid, sigma_subd_varid, timeintervals_varid, lat_varid, lon_varid
    integer              :: N_lon, N_lat, N_time, N_timeslices, N_startstop, N_lon_m, N_lat_m
    integer              :: longitudes_m_varid, latitudes_m_varid, small_SM_range_varid, poor_SMAP_varid, high_ubrmsd_varid
    integer              :: few_obs_varid, low_signal_varid, good_flag_value    

    integer              :: start(3), count(3)
    integer, allocatable :: small_SM_range_flag(:,:), poor_SMAP_flag(:,:), high_ubrmsd_flag(:,:), few_obs_flag(:,:), low_signal_flag(:,:)  

    logical              :: file_exists

    real,    dimension(:), pointer :: tmp_lon(:), tmp_lat(:), tmp_obs(:), tmp_err(:), tmp_jtime(:)
    integer, dimension(:), pointer :: tmp_tile_num

    integer, dimension(N_catf)     :: N_obs_in_tile          

    real, allocatable    :: timeintervals(:,:), latitudes(:,:), longitudes(:,:), tmp_sm(:,:), tmp_sigma(:,:)
    real, allocatable    :: time(:), timeslices(:,:)
    real, allocatable    :: latitudes_m(:,:), longitudes_m(:,:)

    ! temporarily shift lat/lon of obs for computation of nearest tile to
    ! avoid ambiguous assignment of M09 model tile within M36 obs grid cell
    ! (center of M36 grid cell is equidistant from at least two M09 model 
    !  tiles) -- reichle, 23 Aug 2013

    real,      parameter :: tmp_shift_lon = 0.01
    real,      parameter :: tmp_shift_lat = 0.005

    real                 :: date_time_low_hour, date_time_up_hour
    real                 :: tmp1_lon(max_obs), tmp1_lat(max_obs), tmp1_obs(max_obs), tmp1_err(max_obs), tmp1_jtime(max_obs)

    ! -------------------------------------------------------------------

    ! initialize

    nullify( tmp_lon, tmp_lat, tmp_obs, tmp_err, tmp_jtime, tmp_tile_num )

    found_obs = .false.

    ! determine operating time range of sensor

    if (trim(this_obs_param%descr) == 'CYGNSS_SM_6hr' .or. trim(this_obs_param%descr) == 'CYGNSS_SM_daily') then
       date_time_obs_beg = date_time_type(2018, 8, 1, 0, 0, 0,-9999,-9999)
       date_time_obs_end = date_time_type(2100, 1, 1, 0, 0, 0,-9999,-9999)
    else
       err_msg = 'Unknown obs_param%descr: ' // trim(this_obs_param%descr)
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    ! return if date_time falls outside operating time range
    
    if ( datetime_lt_refdatetime(date_time,         date_time_obs_beg) .or.                &
         datetime_lt_refdatetime(date_time_obs_end, date_time)              )  return

    ! make sure assimilation window is no longer than 6 hours

    if (dtstep_assim>6*60*60) then
       err_msg = 'dtstep_assim too long for CYGNSS soil moisture obs'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if
    
    ! determine if reading daily or subdaily obs

    if     (trim(this_obs_param%descr) == 'CYGNSS_SM_daily') then
       dt_obs = 24        ! obs frequency in hours   
    elseif (trim(this_obs_param%descr) == 'CYGNSS_SM_6hr') then
       dt_obs = 6
    else
       err_msg = 'Unknown obs_param%descr: ' // trim(this_obs_param%descr)
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    ! find the time bounds of the assimilation window 
    !   (date_time-dtstep_assim/2,date_time+dtstep_assim/2]

    date_time_low = date_time    
    call augment_date_time( -(dtstep_assim/2), date_time_low)
    date_time_up = date_time    
    call augment_date_time(  (dtstep_assim/2), date_time_up)

    ! get fractional time-of-day (hours) 

    date_time_low_hour = date_time_low%hour + date_time_low%min/60.0 + date_time_low%sec/3600.0
    date_time_up_hour  = date_time_up%hour  + date_time_up%min/60.0  + date_time_up%sec/3600.0

    ! deal with assimilation window that spans 0z

    if (date_time_low_hour > date_time_up_hour) then
       date_time_low_hour = date_time_low_hour - 24.0
    end if

    obs_hour = -9999

    if (dt_obs == 6) then          ! subdaily obs
       if     (date_time_low_hour <  3.0 .and. date_time_up_hour >=  3.0) then
          obs_hour =  3
       elseif (date_time_low_hour <  9.0 .and. date_time_up_hour >=  9.0) then
          obs_hour =  9
       elseif (date_time_low_hour < 15.0 .and. date_time_up_hour >= 15.0) then
          obs_hour = 15
       elseif (date_time_low_hour < 21.0 .and. date_time_up_hour >= 21.0) then
          obs_hour = 21
       end if
    else                           ! daily obs
       if     (date_time_low_hour < 12.0 .and. date_time_up_hour >= 12.0) then
          obs_hour = 12
       end if
    end if

    ! return if assimilation window does not encompass any obs

    if (obs_hour < 0) return

    ! determine filename for CYGNSS obs file

    write (YYYY,'(i4.4)') date_time%year
    write (MM,  '(i2.2)') date_time%month
    write (DD,  '(i2.2)') date_time%day 
    write (HH,  '(i2.2)') date_time%hour 
    write (MI,  '(i2.2)') date_time%min

    ! construct the file name using hardwired name and date_time

    tmpname = 'cyg.ddmi.s'// YYYY // MM // DD //'-030000-e'// YYYY // MM // DD //'-210000.l3.grid-soil-moisture-36km.a32.d33.nc'
        
    tmpfname = trim(this_obs_param%path) // '/Y' // YYYY // '/M' // MM // '/' // trim(tmpname)

    if (logit) write (logunit, '(400A)') 'Reading CYGNSS soil moisture data from file: ', trim(tmpfname)

    ! check if file exists

    inquire(file=tmpfname, exist=file_exists)

    if (.not. file_exists) then
       err_msg = 'CYGNSS SM obs file not found!'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    ! open the NetCDF observation file
    ierr = nf90_open(trim(tmpfname), nf90_nowrite, ncid)

    ! get variable dimension IDs
    ierr = nf90_inq_dimid(ncid, 'lon',        lon_dimid)
    ierr = nf90_inq_dimid(ncid, 'lat',        lat_dimid)
    ierr = nf90_inq_dimid(ncid, 'time',       time_dimid)    
    ierr = nf90_inq_dimid(ncid, 'timeslices', timeslices_dimid)
    ierr = nf90_inq_dimid(ncid, 'startstop',  startstop_dimid)

    ! dimensions sizes
    ierr = nf90_inquire_dimension(ncid, lon_dimid,        len=N_lon)
    ierr = nf90_inquire_dimension(ncid, lat_dimid,        len=N_lat)
    ierr = nf90_inquire_dimension(ncid, time_dimid,       len=N_time)
    ierr = nf90_inquire_dimension(ncid, timeslices_dimid, len=N_timeslices)
    ierr = nf90_inquire_dimension(ncid, startstop_dimid,  len=N_startstop)

    ! get variable IDs
    ierr = nf90_inq_varid(ncid, 'SM_daily',       sm_d_varid)
    ierr = nf90_inq_varid(ncid, 'SM_subdaily',    sm_subd_varid)
    ierr = nf90_inq_varid(ncid, 'SIGMA_daily',    sigma_d_varid)
    ierr = nf90_inq_varid(ncid, 'SIGMA_subdaily', sigma_subd_varid)
    ierr = nf90_inq_varid(ncid, 'timeintervals',  timeintervals_varid)
    ierr = nf90_inq_varid(ncid, 'latitude',       lat_varid)
    ierr = nf90_inq_varid(ncid, 'longitude',      lon_varid)

    ! allocate memory for universal variables
    allocate(timeintervals(N_startstop,  N_timeslices ))
    allocate(latitudes(    N_lon, N_lat               ))
    allocate(longitudes(   N_lon, N_lat               ))
    allocate(tmp_sm(       N_lon, N_lat               ))
    allocate(tmp_sigma(    N_lon, N_lat               ))

    ! define the count array for the NetCDF read operations
    count = (/ N_lon, N_lat, 1 /)
    
    ! read the variables
    ierr = nf90_get_var(ncid, timeintervals_varid, timeintervals)
    ierr = nf90_get_var(ncid, lat_varid, latitudes)
    ierr = nf90_get_var(ncid, lon_varid, longitudes)

    idx = -1

    ! read either subdaily or daily soil moisture and sigma variables
    
    if (dt_obs == 6) then
       do i = 1, N_timeslices
          if ((obs_hour ==  3 .and. (abs(timeintervals(1,i) - 0.0 ) < tolerance)) .or.            &
              (obs_hour ==  9 .and. (abs(timeintervals(1,i) - 0.25) < tolerance)) .or.            &
              (obs_hour == 15 .and. (abs(timeintervals(1,i) - 0.5 ) < tolerance)) .or.            &
              (obs_hour == 21 .and. (abs(timeintervals(1,i) - 0.75) < tolerance))        ) then
              idx = i
              exit
          end if
       end do

       if (idx == -1) then
          write(err_msg, '(A,I2)') 'Error: No matching time interval found for obs_hour = ', obs_hour
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       endif

       start = (/ 1, 1, idx /)
       ierr = nf90_get_var(ncid, sm_subd_varid,    tmp_sm,    start=start, count=count)
       ierr = nf90_get_var(ncid, sigma_subd_varid, tmp_sigma, start=start, count=count)
    
    else                       ! daily obs

       start = (/ 1, 1, 1 /)
       ierr = nf90_get_var(ncid, sm_d_varid,       tmp_sm,    start=start, count=count)
       ierr = nf90_get_var(ncid, sigma_d_varid,    tmp_sigma, start=start, count=count)

    endif

    ! close the obs file
    ierr = nf90_close(ncid)

   ! ----------------------------------------------------------------
   ! AMF, November 2025
   ! Original CYGNSS mask reading section commented out - masks not currently used
   ! Mask originally developed for version 1.0 of CYGNSS soil moisture product and
   ! not believed to be appropriate for version 3.2 product being used here. 
   ! ----------------------------------------------------------------

   !  ! get name for CYGNSS mask file

   !  tmpmaskname = trim(this_obs_param%maskpath) // '/' // trim(this_obs_param%maskname) // '.nc'

   !  inquire(file=tmpfname, exist=file_exists)

   !  if (.not. file_exists) then
   !     err_msg = 'CYGNSS mask file not found!'
   !     call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
   !  end if

   !  ! open the CYGNSS mask file

   !  ierr = nf90_open(trim(tmpmaskname), nf90_nowrite, ncid)

   !  ! get variable dimension IDs
   !  ierr = nf90_inq_dimid(ncid, 'lon', lon_dimid)
   !  ierr = nf90_inq_dimid(ncid, 'lat', lat_dimid)

   !  ! dimensions sizes
   !  ierr = nf90_inquire_dimension(ncid, lon_dimid, len=N_lon_m)
   !  ierr = nf90_inquire_dimension(ncid, lat_dimid, len=N_lat_m)

   !  ! get variable IDs
   !  ierr = nf90_inq_varid(ncid, 'longitude',           longitudes_m_varid)
   !  ierr = nf90_inq_varid(ncid, 'latitude',            latitudes_m_varid)
   !  ierr = nf90_inq_varid(ncid, 'flag_small_SM_range', small_SM_range_varid)
   !  ierr = nf90_inq_varid(ncid, 'flag_poor_SMAP',      poor_SMAP_varid)
   !  ierr = nf90_inq_varid(ncid, 'flag_high_ubrmsd',    high_ubrmsd_varid)
   !  ierr = nf90_inq_varid(ncid, 'flag_few_obs',        few_obs_varid)
   !  ierr = nf90_inq_varid(ncid, 'flag_low_signal',     low_signal_varid)

   !  ! allocate memory for the variables
   !  allocate(latitudes_m(        N_lon_m, N_lat_m))
   !  allocate(longitudes_m(       N_lon_m, N_lat_m))
   !  allocate(small_SM_range_flag(N_lon_m, N_lat_m))
   !  allocate(poor_SMAP_flag(     N_lon_m, N_lat_m))
   !  allocate(high_ubrmsd_flag(   N_lon_m, N_lat_m))
   !  allocate(few_obs_flag(       N_lon_m, N_lat_m))
   !  allocate(low_signal_flag(    N_lon_m, N_lat_m))

   !  ! read the variables
   !  ierr = nf90_get_var(ncid, latitudes_m_varid,    latitudes_m)
   !  ierr = nf90_get_var(ncid, longitudes_m_varid,   longitudes_m)
   !  ierr = nf90_get_var(ncid, small_SM_range_varid, small_SM_range_flag)
   !  ierr = nf90_get_var(ncid, poor_SMAP_varid,      poor_SMAP_flag)
   !  ierr = nf90_get_var(ncid, high_ubrmsd_varid,    high_ubrmsd_flag)
   !  ierr = nf90_get_var(ncid, few_obs_varid,        few_obs_flag)
   !  ierr = nf90_get_var(ncid, low_signal_varid,     low_signal_flag)

   !  ! close the mask file
   !  ierr = nf90_close(ncid)  

   !  ! check the obs data and mask data are the same resolution
   !  if (N_lon /= N_lon_m .or. N_lat /= N_lat_m) then
   !     err_msg = 'The mask file ' // trim(this_obs_param%maskname) // ' does not match the obs resolution'
   !     call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
   !  end if

   !  good_flag_value = 255  ! should really be 0 but is 255 because of unsigned v. signed byte issues

    ! fill tmp arrays
    N_obs = 0

    do i = 1, N_lon
        do j = 1, N_lat
            ! if (tmp_sm(i,j) .ne. this_obs_param%nodata      .and.         &
            !     small_SM_range_flag(i,j) == good_flag_value .and.         &
            !     poor_SMAP_flag(i,j)      == good_flag_value .and.         &
            !     high_ubrmsd_flag(i,j)    == good_flag_value .and.         &
            !     few_obs_flag(i,j)        == good_flag_value .and.         &
            !     low_signal_flag(i,j)     == good_flag_value ) then

            if (tmp_sm(i,j) .ne. this_obs_param%nodata) then
                
                ! valid observation
                N_obs = N_obs + 1
                if (N_obs > max_obs) then
                    err_msg = 'Attempting to read too many obs - how long is your assimilation window?'
                    call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
                end if
                tmp1_lon(  N_obs) = longitudes(i,j)
                tmp1_lat(  N_obs) = latitudes( i,j)
                tmp1_obs(  N_obs) = tmp_sm(    i,j)
                tmp1_err(  N_obs) = tmp_sigma( i,j)
                tmp1_jtime(N_obs) = datetime_to_J2000seconds( date_time, J2000_epoch_id )
            end if
        end do
    end do

    ! write "obslog" file

    if (write_obslog) then

       YYYYMMDD_HHMMSSz = date_time2string(date_time)

       tmpstr80 = trim(Iam) // '()'

       write (tmpstr12,'(i12)') N_obs

       call add_to_obslog( YYYYMMDD_HHMMSSz, this_obs_param%descr, tmpstr80, &
            tmpstr12, tmpfname )

    end if

    if (logit) then
          
      write (logunit,*) 'read_obs_sm_CYGNSS: read ', N_obs, ' at date_time = ', date_time, ' from: ', tmpfname
      write (logunit,*) '----------'
      write (logunit,*) 'max(obs)=',maxval(tmp1_obs(1:N_obs)), ',  min(obs)=',minval(tmp1_obs(1:N_obs)), &
           ',  avg(obs)=',sum(tmp1_obs(1:N_obs))/N_obs
      
    end if    

    allocate(tmp_lon(  N_obs))
    allocate(tmp_lat(  N_obs))
    allocate(tmp_obs(  N_obs))
    allocate(tmp_err(  N_obs))
    allocate(tmp_jtime(N_obs))

    tmp_lon   = tmp1_lon(  1:N_obs)
    tmp_lat   = tmp1_lat(  1:N_obs)
    tmp_obs   = tmp1_obs(  1:N_obs)
    tmp_err   = tmp1_err(  1:N_obs)
    tmp_jtime = tmp1_jtime(1:N_obs)
  
    ! ----------------------------------------------------------------
    !
    !    for each observation
    !     a) determine grid cell that contains lat/lon
    !     b) determine tile within grid cell that contains lat/lon

    if (N_obs>0) then
       
      allocate(tmp_tile_num(N_obs))
      
      ! shift M36 obs lat/lon for proper assignment if tile space M09/M03/M01 (tiles nest in M36)
      ! (as for the SMAP L1C obs readers)
      
      if ( index(obs2tile_grid_f%gridtype, 'EASEv2_M09')  /=0 .or.         &
           index(obs2tile_grid_f%gridtype, 'EASEv2-M09')  /=0 .or.         &       ! allow outdated grid name only for M09
           index(obs2tile_grid_f%gridtype, 'EASEv2_M03')  /=0 .or.         &
           index(obs2tile_grid_f%gridtype, 'EASEv2_M01')  /=0       ) then
         
         call get_tile_num_for_obs(N_catf, tile_coord_f,                   &
              obs2tile_grid_f,  tile_grid_g_ESMF,                          &
              N_tile_in_cell_ij, tile_num_in_cell_ij,                      &
              N_obs, tmp_lat, tmp_lon,                                     &
              this_obs_param,                                              &
              tmp_tile_num,                                                &
              tmp_shift_lat, tmp_shift_lon )
         
      else
         
         call get_tile_num_for_obs(N_catf, tile_coord_f,                   &
              obs2tile_grid_f,  tile_grid_g_ESMF,                          &
              N_tile_in_cell_ij, tile_num_in_cell_ij,                      &
              N_obs, tmp_lat, tmp_lon,                                     &
              this_obs_param,                                              &
              tmp_tile_num )
         
      end if
      
      ! ----------------------------------------------------------------
      !
      !     compute super-obs for each tile from all obs w/in that tile
      !     (also eliminate observations that are not in domain)
      
      CYGNSS_sm   = 0.
      CYGNSS_lon  = 0.
      CYGNSS_lat  = 0.
      CYGNSS_time = 0.0D0
      
      N_obs_in_tile = 0
      
      do ii=1,N_obs
         
         ind = tmp_tile_num(ii)   ! 1<=tmp_tile_num<=N_catf (unless nodata)
         
         if (ind>0) then         ! this step eliminates obs outside domain
            
            CYGNSS_sm(  ind) = CYGNSS_sm(  ind) + tmp_obs(  ii)
            CYGNSS_lon( ind) = CYGNSS_lon( ind) + tmp_lon(  ii)
            CYGNSS_lat( ind) = CYGNSS_lat( ind) + tmp_lat(  ii)
            CYGNSS_time(ind) = tmp_jtime(ii)                      ! time is the same for all observations
            
            N_obs_in_tile(ind) = N_obs_in_tile(ind) + 1
            
         end if
         
      end do

      ! normalize and set obs error std-dev

      do ii=1,N_catf
         
         ! set observation error standard deviation 
        
         CYGNSS_sm_std(ii) = this_obs_param%errstd          ! volumetric units (m3 m-3)

         ! normalize

         if (N_obs_in_tile(ii)>1) then
            
            CYGNSS_sm(    ii) = CYGNSS_sm(  ii)/real(N_obs_in_tile(ii))
            CYGNSS_lon(   ii) = CYGNSS_lon( ii)/real(N_obs_in_tile(ii))
            CYGNSS_lat(   ii) = CYGNSS_lat( ii)/real(N_obs_in_tile(ii))
            
         elseif (N_obs_in_tile(ii)==0) then
            
            CYGNSS_sm(    ii) = this_obs_param%nodata
            CYGNSS_lon(   ii) = this_obs_param%nodata
            CYGNSS_lat(   ii) = this_obs_param%nodata
            CYGNSS_time(  ii) = real(this_obs_param%nodata,kind(0.0D0))
            CYGNSS_sm_std(ii) = this_obs_param%nodata
            
         else
            
            ! nothing to do if N_obs_in_tile(ii)==1 (and assuming N_obs_in_tile is never negative)
            
         end if
         
      end do
      
      ! clean up
      
      if (associated(tmp_tile_num)) deallocate(tmp_tile_num)
      
      if (any(N_obs_in_tile>0)) then
       
         found_obs = .true.
         
      else 
         
         found_obs = .false.
         
      end if
      
   end if
   
   ! clean up

   if (allocated(timeintervals))        deallocate(timeintervals)
   if (allocated(latitudes))            deallocate(latitudes)
   if (allocated(longitudes))           deallocate(longitudes)
   if (allocated(tmp_sm))               deallocate(tmp_sm)
   if (allocated(tmp_sigma))            deallocate(tmp_sigma)
   if (allocated(latitudes_m))          deallocate(latitudes_m)
   if (allocated(longitudes_m))         deallocate(longitudes_m)
   if (allocated(small_SM_range_flag))  deallocate(small_SM_range_flag)
   if (allocated(poor_SMAP_flag))       deallocate(poor_SMAP_flag)
   if (allocated(high_ubrmsd_flag))     deallocate(high_ubrmsd_flag)
   if (allocated(few_obs_flag))         deallocate(few_obs_flag)
   if (allocated(low_signal_flag))      deallocate(low_signal_flag)
   
   if (associated(tmp_obs))      deallocate(tmp_obs)
   if (associated(tmp_lon))      deallocate(tmp_lon)
   if (associated(tmp_lat))      deallocate(tmp_lat)
   if (associated(tmp_jtime))    deallocate(tmp_jtime)

  end subroutine read_obs_sm_CYGNSS

  ! ***************************************************************************

  subroutine read_obs_cygnss_l1_replace_token(string, token, value)

    ! Replace all occurrences of a fixed-width date token in string.
    ! Keep synchronized with cygnss_preproc_replace_token().

    implicit none

    character(len=*), intent(inout) :: string
    character(len=*), intent(in)    :: token
    character(len=*), intent(in)    :: value

    integer :: ind

    ind = index(string, token)

    do while (ind > 0)
       string = string(:ind-1) // value // string(ind+len(token):)
       ind = index(string, token)
    end do

  end subroutine read_obs_cygnss_l1_replace_token

  ! ***************************************************************************

  subroutine read_obs_cygnss_l1_make_fname(this_obs_param, date_time_file, fname)

    ! Build the daily CYGNSS L1 scalar filename from a root path and a
    ! date-tokenized filename template.

    implicit none

    type(obs_param_type), intent(in)  :: this_obs_param
    type(date_time_type), intent(in)  :: date_time_file
    character(len=400),   intent(out) :: fname

    integer :: lpath

    character(len=4)   :: yyyy
    character(len=2)   :: mm, dd
    character(len=400) :: filename

    character(len=*), parameter :: Iam = 'read_obs_cygnss_l1_make_fname'

    fname = ''

    if ((len_trim(this_obs_param%path) == 0) .or. (len_trim(this_obs_param%name) == 0)) then
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'empty CYGNSS L1 scalar path/name')
    end if

    lpath = len_trim(this_obs_param%path)

    write(yyyy,'(I4.4)') date_time_file%year
    write(mm,  '(I2.2)') date_time_file%month
    write(dd,  '(I2.2)') date_time_file%day

    filename = trim(this_obs_param%name)
    call read_obs_cygnss_l1_replace_token(filename, 'yyyymmdd', yyyy//mm//dd)

    if (this_obs_param%path(lpath:lpath) == '/') then
       fname = trim(this_obs_param%path) // 'Y' // yyyy // '/M' // mm // '/' // trim(filename)
    else
       fname = trim(this_obs_param%path) // '/Y' // yyyy // '/M' // mm // '/' // trim(filename)
    end if

  end subroutine read_obs_cygnss_l1_make_fname

  ! ***************************************************************************

  subroutine read_obs_cygnss_l1_scalar(                                         &
       date_time, dtstep_assim, N_catd, tile_coord, tile_grid_d,                &
       this_obs_param,                                                          &
       found_obs, CYGNSS_obs, CYGNSS_obs_std, CYGNSS_lon, CYGNSS_lat, CYGNSS_time )

    !---------------------------------------------------------------------
    !
    ! Read the preprocessed CYGNSS Level-1 local DDM-crop scalar coefficient
    ! product. The GEOSldas observation collection path currently supports at
    ! most one observation per tile and species, so this first bridge assigns
    ! each scalar observation to its nearest specular-point owner tile.
    !
    ! The coefficient/support arrays are read later by cygnss_preprocessed_obs;
    ! this reader only creates the observed-value arrays that the standard
    ! EnKF observation collection code expects.
    !
    ! Product contract:
    ! - product_type = cygnss_tile_coefficient_preprocessor_netcdf
    ! - schema_version = 0.5
    ! - sp_nearest_tile_ig/jg are globally-stable M36 EASE-grid column/row
    !   indices for the specular point's nearest tile; the owner tile is
    !   found by matching these against this experiment's local tile_coord,
    !   the same approach used for support tiles in cygnss_preprocessed_obs.
    !   (sp_nearest_tile_index0/index1 are experiment-specific -- tied to
    !   whatever domain the preprocessor itself was run against -- and are
    !   only valid as a direct local tile number for that same domain.)
    ! - observed_y_db is the scalar observed value in dB.
    !
    ! amfox+codex, 20 May 2026
    !
    ! --------------------------------------------------------------------

    use netcdf
    implicit none

    type(date_time_type), intent(in) :: date_time

    integer, intent(in) :: dtstep_assim, N_catd

    type(tile_coord_type), dimension(:), pointer :: tile_coord

    type(grid_def_type), intent(in) :: tile_grid_d

    type(obs_param_type), intent(in) :: this_obs_param

    logical, intent(out)                    :: found_obs

    real,    intent(out), dimension(N_catd) :: CYGNSS_obs
    real,    intent(out), dimension(N_catd) :: CYGNSS_obs_std
    real,    intent(out), dimension(N_catd) :: CYGNSS_lon, CYGNSS_lat
    real*8,  intent(out), dimension(N_catd) :: CYGNSS_time

    character(4),      parameter :: J2000_epoch_id = 'TT12'
    character(len=*),  parameter :: Iam = 'read_obs_cygnss_l1_scalar'
    real,              parameter :: huge_distance = 1.0e30

    type(date_time_type) :: date_time_low, date_time_up, date_time_file

    character(400) :: err_msg
    character(400) :: tmpfname
    character(100) :: product_type, schema_version
    character(300) :: ldas_state, mwrtm_param
    character( 16) :: product_grid, grid_attr

    integer :: i, j, owner_tilenum
    integer :: ncid, dimid, varid
    integer :: N_obs, N_read, N_kept, N_duplicate, N_bad_owner, N_outside_time
    integer :: N_files_read

    integer, allocatable :: owner_tile_ig(:), owner_tile_jg(:)
    integer, allocatable :: obs_year(:), obs_day(:)

    logical :: file_exists

    real :: tol
    real, allocatable :: obs_db(:)
    real, allocatable :: obs_lon(:), obs_lat(:)
    real, allocatable :: owner_distance(:)
    real, allocatable :: best_owner_distance(:)

    real*8 :: J2000_seconds_low, J2000_seconds_up, J2000_seconds_obs
    real*8, allocatable :: obs_seconds_utc(:)

    found_obs = .false.

    CYGNSS_obs     = this_obs_param%nodata
    CYGNSS_obs_std = this_obs_param%errstd
    CYGNSS_lon     = tile_coord%com_lon
    CYGNSS_lat     = tile_coord%com_lat
    CYGNSS_time    = datetime_to_J2000seconds(date_time, J2000_epoch_id)

    ! ----------------------------------------------------------------
    !
    ! The default namelist entry is disabled. Avoid requiring a product file
    ! until diagnostics or assimilation are explicitly requested.

    if (.not. this_obs_param%assim .and. .not. this_obs_param%getinnov) return

    date_time_low = date_time
    call augment_date_time( -(dtstep_assim/2), date_time_low )
    date_time_up = date_time
    call augment_date_time(  (dtstep_assim/2), date_time_up )

    J2000_seconds_low = datetime_to_J2000seconds(date_time_low, J2000_epoch_id)
    J2000_seconds_up  = datetime_to_J2000seconds(date_time_up,  J2000_epoch_id)

    allocate(best_owner_distance(N_catd))
    best_owner_distance = huge_distance
    tol = abs(this_obs_param%nodata*nodata_tolfrac_generic)

    N_files_read   = 0
    N_read         = 0
    N_duplicate    = 0
    N_bad_owner    = 0
    N_outside_time = 0

    ! This loop spans calendar days so a 00z-centered window can pull in the
    ! tail of the previous UTC day. With the current CYGNSS L1 scalar
    ! preprocessor's daily-merge convention (see the M36 best-observation
    ! daily workflow in CYGNSS_operator), this is a no-op for the previous
    ! day's own file: each target day's preprocessed file already has its
    ! own window 0 built from the prior day's 22:30-24:00 tail, so every row
    ! in the previous day's file has a timestamp at or before that day's own
    ! last window upper bound and will always fail the time filter below.
    ! Kept generic rather than special-cased, in case a future preprocessor
    ! organizes daily files without pre-folding the tail this way.

    date_time_file = date_time_type(date_time_low%year, date_time_low%month, date_time_low%day, &
         0, 0, 0, -9999, -9999)

    do while (datetime_le_refdatetime(date_time_file, date_time_up))

    call read_obs_cygnss_l1_make_fname(this_obs_param, date_time_file, tmpfname)

    inquire(file=trim(tmpfname), exist=file_exists)

    if (.not. file_exists) then
       if (logit) write (logunit, '(400A)') 'Skipping missing CYGNSS L1 scalar data file: ', trim(tmpfname)
       call augment_date_time(86400, date_time_file)
       cycle
    end if

    if (logit) write (logunit, '(400A)') 'Reading CYGNSS L1 scalar data from file: ', trim(tmpfname)

    N_files_read = N_files_read + 1

    call read_obs_nc_check(nf90_open(trim(tmpfname), nf90_nowrite, ncid), Iam, 'open CYGNSS L1 scalar file')

    product_type   = ''
    schema_version = ''
    ldas_state     = ''
    mwrtm_param    = ''
    product_grid   = ''
    grid_attr      = ''

    call read_obs_nc_check(nf90_get_att(ncid, NF90_GLOBAL, 'product_type', product_type), Iam, 'read product_type')
    call read_obs_nc_check(nf90_get_att(ncid, NF90_GLOBAL, 'schema_version', schema_version), Iam, 'read schema_version')

    if (nf90_get_att(ncid, NF90_GLOBAL, 'grid', grid_attr) /= nf90_noerr) grid_attr = ''

    if (nf90_get_att(ncid, NF90_GLOBAL, 'ldas_state', ldas_state) /= nf90_noerr) ldas_state = ''
    if (nf90_get_att(ncid, NF90_GLOBAL, 'mwrtm_param', mwrtm_param) /= nf90_noerr) mwrtm_param = ''

    ! Fail fast if the file is not the preprocessed scalar coefficient product
    ! expected by both this reader and cygnss_preprocessed_obs.

    if (trim(product_type) /= 'cygnss_tile_coefficient_preprocessor_netcdf') then
       err_msg = 'unexpected CYGNSS product_type: ' // trim(product_type)
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    if (trim(schema_version) /= '0.5') then
       err_msg = 'unexpected CYGNSS schema_version: ' // trim(schema_version) // ' (expected 0.5)'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    ! Schema-0.5 files declare their EASE grid explicitly via the 'grid'
    ! global attribute - trust that over guessing. Abort rather than silently
    ! mapping an M36 product into an M09 run, or vice versa.
    !
    ! Fall back to substring-matching the filename/provenance attributes only
    ! for older files without a 'grid' attribute. Note this fallback must not
    ! search the full path (tmpfname) - the preprocessor's Y<year>/M<month>
    ! directory layout means any September file's path contains "M09", which
    ! previously collided with the 9-km grid code and clobbered a correct M36
    ! filename match.

    if (trim(grid_attr) /= '') then

       product_grid = trim(grid_attr)

    else

       if (index(ldas_state, 'M36') /= 0 .or. index(ldas_state, 'm36') /= 0 .or. &
           index(mwrtm_param,'M36') /= 0 .or. index(mwrtm_param,'m36') /= 0) product_grid = 'M36'

       if (index(ldas_state, 'M09') /= 0 .or. index(ldas_state, 'm09') /= 0 .or. &
           index(mwrtm_param,'M09') /= 0 .or. index(mwrtm_param,'m09') /= 0) product_grid = 'M09'

    end if

    if (trim(product_grid) == '') then
       err_msg = 'cannot determine CYGNSS coefficient product grid from filename or product metadata'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    if (index(tile_grid_d%gridtype, trim(product_grid)) == 0) then
       err_msg = 'CYGNSS coefficient product grid ' // trim(product_grid) // &
            ' does not match model tile grid ' // trim(tile_grid_d%gridtype)
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    call read_obs_nc_check(nf90_inq_dimid(ncid, 'obs', dimid), Iam, 'inq obs dim')
    call read_obs_nc_check(nf90_inquire_dimension(ncid, dimid, len=N_obs), Iam, 'inquire obs dim')

    allocate(owner_tile_ig(N_obs))
    allocate(owner_tile_jg(N_obs))
    allocate(obs_year(N_obs))
    allocate(obs_day(N_obs))
    allocate(obs_db(N_obs))
    allocate(obs_lon(N_obs))
    allocate(obs_lat(N_obs))
    allocate(owner_distance(N_obs))
    allocate(obs_seconds_utc(N_obs))

    call read_obs_nc_check(nf90_inq_varid(ncid, 'sp_nearest_tile_ig', varid), Iam, 'inq sp_nearest_tile_ig')
    call read_obs_nc_check(nf90_get_var(ncid, varid, owner_tile_ig), Iam, 'read sp_nearest_tile_ig')

    call read_obs_nc_check(nf90_inq_varid(ncid, 'sp_nearest_tile_jg', varid), Iam, 'inq sp_nearest_tile_jg')
    call read_obs_nc_check(nf90_get_var(ncid, varid, owner_tile_jg), Iam, 'read sp_nearest_tile_jg')

    call read_obs_nc_check(nf90_inq_varid(ncid, 'observed_y_db', varid), Iam, 'inq observed_y_db')
    call read_obs_nc_check(nf90_get_var(ncid, varid, obs_db), Iam, 'read observed_y_db')

    call read_obs_nc_check(nf90_inq_varid(ncid, 'sp_lon', varid), Iam, 'inq sp_lon')
    call read_obs_nc_check(nf90_get_var(ncid, varid, obs_lon), Iam, 'read sp_lon')

    call read_obs_nc_check(nf90_inq_varid(ncid, 'sp_lat', varid), Iam, 'inq sp_lat')
    call read_obs_nc_check(nf90_get_var(ncid, varid, obs_lat), Iam, 'read sp_lat')

    call read_obs_nc_check(nf90_inq_varid(ncid, 'sp_nearest_tile_distance_km', varid), Iam, 'inq sp_nearest_tile_distance_km')
    call read_obs_nc_check(nf90_get_var(ncid, varid, owner_distance), Iam, 'read sp_nearest_tile_distance_km')

    call read_obs_nc_check(nf90_inq_varid(ncid, 'year', varid), Iam, 'inq year')
    call read_obs_nc_check(nf90_get_var(ncid, varid, obs_year), Iam, 'read year')

    call read_obs_nc_check(nf90_inq_varid(ncid, 'day', varid), Iam, 'inq day')
    call read_obs_nc_check(nf90_get_var(ncid, varid, obs_day), Iam, 'read day')

    call read_obs_nc_check(nf90_inq_varid(ncid, 'ddm_timestamp_utc_sec', varid), Iam, 'inq ddm_timestamp_utc_sec')
    call read_obs_nc_check(nf90_get_var(ncid, varid, obs_seconds_utc), Iam, 'read ddm_timestamp_utc_sec')

    call read_obs_nc_check(nf90_close(ncid), Iam, 'close CYGNSS L1 scalar file')

    ! Keep observations in the same half-open assimilation window used by
    ! the rest of the EnKF readers:
    !
    !     (date_time - dtstep_assim/2, date_time + dtstep_assim/2]

    N_read = N_read + N_obs

    do i=1,N_obs

       ! Match the specular point's nearest-tile (ig,jg) against this
       ! experiment's local tile space to find the local owner tile number.
       ! ig/jg are globally stable, so this works regardless of whether the
       ! preprocessor was run against this same domain or a different
       ! (eg. global) one.

       owner_tilenum = -1
       do j = 1, N_catd
          if (tile_coord(j)%i_indg == owner_tile_ig(i) .and. &
              tile_coord(j)%j_indg == owner_tile_jg(i)) then
             owner_tilenum = j
             exit
          end if
       end do

       if (owner_tilenum < 1) then
          N_bad_owner = N_bad_owner + 1
          cycle
       end if

       if (abs(obs_db(i)-this_obs_param%nodata) <= tol) cycle

       ! same function as the operator's cache (cygnss_preprocessed_obs), so that
       ! Observations%time identifies this obs in the coefficient product

       J2000_seconds_obs = cygnss_l1_obs_J2000(obs_year(i), obs_day(i), obs_seconds_utc(i))

       if (J2000_seconds_obs <= J2000_seconds_low .or. J2000_seconds_obs > J2000_seconds_up) then
          N_outside_time = N_outside_time + 1
          cycle
       end if

       ! If more than one scalar observation maps to the same owner tile,
       ! retain the one whose specular point is closest to that tile. This
       ! keeps the first implementation consistent with the one-observation-
       ! per-tile collection machinery.

       if (owner_distance(i) < best_owner_distance(owner_tilenum)) then
          if (best_owner_distance(owner_tilenum) < huge_distance) N_duplicate = N_duplicate + 1

          CYGNSS_obs(owner_tilenum)     = obs_db(i)
          CYGNSS_obs_std(owner_tilenum) = this_obs_param%errstd
          CYGNSS_lon(owner_tilenum)     = obs_lon(i)
          CYGNSS_lat(owner_tilenum)     = obs_lat(i)
          CYGNSS_time(owner_tilenum)    = J2000_seconds_obs

          best_owner_distance(owner_tilenum) = owner_distance(i)
       else
          N_duplicate = N_duplicate + 1
       end if

    end do

    deallocate(owner_tile_ig)
    deallocate(owner_tile_jg)
    deallocate(obs_year)
    deallocate(obs_day)
    deallocate(obs_db)
    deallocate(obs_lon)
    deallocate(obs_lat)
    deallocate(owner_distance)
    deallocate(obs_seconds_utc)

    call augment_date_time(86400, date_time_file)

    end do

    if (N_files_read == 0) then
       err_msg = 'no CYGNSS L1 scalar obs files found for assimilation window'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    N_kept = count(best_owner_distance < huge_distance)
    found_obs = N_kept > 0

    if (logit) then
       write (logunit,*) 'CYGNSS preprocessed obs daily files read: ', N_files_read
       write (logunit,*) 'CYGNSS preprocessed obs read: ', N_read
       write (logunit,*) 'CYGNSS preprocessed obs kept one-per-owner-tile: ', N_kept
       write (logunit,*) 'CYGNSS preprocessed obs dropped duplicate-owner-tile: ', N_duplicate
       write (logunit,*) 'CYGNSS preprocessed obs dropped bad owner tile: ', N_bad_owner
       write (logunit,*) 'CYGNSS preprocessed obs outside assimilation window: ', N_outside_time
    end if

    deallocate(best_owner_distance)

  end subroutine read_obs_cygnss_l1_scalar


  ! ***************************************************************************

  subroutine read_sm_ASCAT_bin( &
       N_files, fnames, N_data, lon, lat, sm_ASCAT, ease_col, ease_row )
    
    ! read soil moisture data from one or more ASCAT bin files
    !
    ! return ONLY valid data points (ie. excluding no-data-values)
    ! 
    ! no QC in addition to what was done in matlab-preprocessing
    !
    ! DRAPER, May 2011
    ! based on read_ae_sm_LPRM_bin
    !
    ! DRAPER, July 2012
    ! updated, for inclusion of SDS  error in ASCAT file 
    ! (error info currently not saved)

    implicit none
    
    integer, intent(in) :: N_files
    
    character(*), dimension(N_files), intent(in) :: fnames
    
    integer, intent(out) :: N_data
    
    real, dimension(:), pointer :: lon, lat, sm_ASCAT  ! output
    
    integer, dimension(:), pointer, optional :: ease_col, ease_row ! output
    
    ! local variables
    
    logical :: must_stop
    
    integer, dimension(N_files) :: N_data_tmp
    
    integer :: i, j, k_off
    
    integer, dimension(:), allocatable :: tmpintvec
    real,    dimension(:), allocatable :: tmprealvec
    
    character(len=*), parameter :: Iam = 'read_sm_ASCAT_bin'
    character(len=400) :: err_msg

    ! -------------------------------------------------------------
    
    ! make sure pointers are not allocated or associated
    
    must_stop = .false.
    
    if ( associated(lon) .or. associated(lat) .or. associated(sm_ASCAT) ) then
       must_stop = .true.
    end if
    
    if ( present(ease_col) ) then         
       if (associated(ease_col))  must_stop = .true.
    end if
    
    if ( present(ease_row) ) then
       if (associated(ease_row))  must_stop = .true.
    end if
    
    if (must_stop) then
       err_msg = 'output pointers must not be ' // &
            'associated or allocated on input.'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if
    
    
    !write (logunit,*) 'read_ae_sm_LPRM_bin(): output pointers must not be ' // &
    !     'associated or allocated on input. STOPPING.'
    !stop
    !
    !end if
    
    ! determine number of data to be read from each file
    
    N_data = 0
    
    do j=1,N_files
       
       ! open file 
       
       open( 10, file=trim(fnames(j)), form='unformatted',convert='big_endian', action='read' )
       
       read( 10) N_data_tmp(j)
       
       close(10, status='keep')
       
    end do
    
    ! allocate pointers (must be deallocated outside this subroutine!)
    
    N_data = sum(N_data_tmp)
    
    allocate(lon(     N_data))
    allocate(lat(     N_data))
    allocate(sm_ASCAT(N_data))
    
    if (present(ease_col))  allocate(ease_col(N_data))
    if (present(ease_row))  allocate(ease_row(N_data))
    
    ! read data into arrays, concatenate data from N_files files
    
    ! format of AMSR_sm_LPRM_EASE_bin files:
    !
    ! record  1 -- N_data            int*4
    ! record  2 -- lon(  1:N_data)   real*4    
    ! record  3 -- lat(  1:N_data)   real*4    
    ! record  4 -- sds(  1:N_data)   real*4    
    ! record  5 -- sds_noise (1:N_data) real*4 
    ! record  6 -- ind_i(1:N_data)   int*4    zero-based (!) EASE row index
    ! record  7 -- ind_j(1:N_data)   int*4    zero-based (!) EASE col index
        
    k_off = 0
    
    do j=1,N_files
       
       allocate(tmprealvec(N_data_tmp(j)))
       
       if (present(ease_col))  allocate(tmpintvec(N_data_tmp(j)))
       
       open (10, file=trim(fnames(j)),  form='unformatted', convert='big_endian',  action='read' )
       
       ! re-read N_data
       
       read (10) N_data_tmp(j)       
       
       ! read data as needed 
       
       read (10) tmprealvec; lon(k_off+1:k_off+N_data_tmp(j)) = tmprealvec    
       read (10) tmprealvec; lat(k_off+1:k_off+N_data_tmp(j)) = tmprealvec    
       
       read (10) tmprealvec; sm_ASCAT(k_off+1:k_off+N_data_tmp(j)) = tmprealvec
       
       ! skip record with error 
       
       read (10) !  tmprealvec; er_ASCAT(k_off+1:k_off+N_data_tmp(j)) = tmprealvec
       
       if (present(ease_col) .and. present(ease_row)) then
          
          read (10) tmpintvec; ease_col(k_off+1:k_off+N_data_tmp(j)) = tmpintvec
          read (10) tmpintvec; ease_row(k_off+1:k_off+N_data_tmp(j)) = tmpintvec
          
       end if
       
       ! clean up
       
       close(10, status='keep')
       
       deallocate(tmprealvec)
       if (allocated(tmpintvec))  deallocate(tmpintvec)
       
       ! prepare next j
       
       k_off = k_off + N_data_tmp(j)
       
    end do
    
    ! -------------------------------------
    !
    ! eliminate no-data-values 
    
    j = 0
    
    do i=1,N_data
       
       if (sm_ASCAT(i)>0.) then                     ! any neg is nodata
          
          j=j+1
          
          sm_ASCAT(j) = sm_ASCAT(i)
          lon(j)       = lon(i)
          lat(j)       = lat(i)
          if (present(ease_col))  ease_col(j) = ease_col(i)
          if (present(ease_row))  ease_row(j) = ease_row(i)
          
       end if
       
    end do
    
    N_data = j
    
  end subroutine read_sm_ASCAT_bin

  ! *****************************************************************
  
  subroutine read_obs_LaRC_Tskin(                                &
       date_time, dtstep_assim, N_catf, tile_coord_f,            &
       obs2tile_grid_f, tile_grid_g_ESMF,                        &
       N_tile_in_cell_ij, tile_num_in_cell_ij,                   &
       this_obs_param,                                           &
       found_obs, ts_LARC, std_ts_LARC )

    !---------------------------------------------------------------------
    ! 
    !  Subroutine to read in Tskin from LaRC. 
    !  Draper, June 2012.  
    !
    ! --------------------------------------------------------------------
        
    implicit none
    
    ! inputs:
    
    type(date_time_type), intent(in) :: date_time
    
    integer, intent(in) :: dtstep_assim, N_catf
    
    type(tile_coord_type), dimension(:), pointer :: tile_coord_f ! input
    
    type(grid_def_type), intent(in) :: obs2tile_grid_f

    type(ESMF_Grid),     intent(in) :: tile_grid_g_ESMF   ! needed for obs-to-tile mapping in cube-sphere tile space        
    
    integer, dimension(obs2tile_grid_f%N_lon,obs2tile_grid_f%N_lat), intent(in) :: &
         N_tile_in_cell_ij

    integer, dimension(:,:,:), pointer :: tile_num_in_cell_ij   ! input

    type(obs_param_type), intent(in) :: this_obs_param
    
    ! outputs:
    
    real,    intent(out), dimension(N_catf) :: ts_LARC
    real,    intent(out), dimension(N_catf) :: std_ts_LARC
    logical, intent(out)                    :: found_obs
    
    ! ---------------
    
    real, parameter :: min_Tskin = 200.
    real, parameter :: max_Tskin = 370.
    
    real, parameter :: tol = 1.e-2
    
    ! Offsets taken 
    
    integer        :: ts_time_offset   ! in seconds
    
    character(6)   :: DDHHMM
    character(6)   :: YYYYMM
    
    type(date_time_type) :: date_time_tmp
    
    integer :: i, ind, N_tmp, N_files
    
    ! 24 = max number of files in one cycle
    ! (assumes daily assim cycle, and hourly files) 
    
    character(300), dimension(24)              :: fnames
    
    real,           dimension(:),      pointer :: tmp_obs, tmp_lat, tmp_lon
    
    integer,        dimension(N_catf)          :: N_obs_in_tile
    
    integer,        dimension(:),      pointer :: tmp_tile_num
    
    character(300)  :: tmp_fname
        
    logical         :: ex
    
    integer         :: MM 
    
    character(len=*), parameter :: Iam = 'read_obs_LaRC_Tskin'

    ! -------------------------------------------------------------------
    
    nullify( tmp_obs, tmp_lat, tmp_lon , tmp_tile_num)    
    
    ! ---------------
    
    ! initialize
        
    ! time stampes are at start of scan. MET-09 scans much faster than others
    
    select case (trim(this_obs_param%descr))
       
    case ('LaRC_tskin-GOESE','LaRC_tskin-GOESW', 'LaRC_tskin-FY2E-') 
       
       ts_time_offset=26*60/2 

    case ('LaRC_tskin-MTST2')
       
       ts_time_offset=28*60/2 
       
    case ('LaRC_tskin-MET09') 
       
       ts_time_offset=12*60/2
       
    case default     
       
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'unknown obs_param%descr')
       
    end select
    
    found_obs = .false.
    
    ! find files that are within half-open interval 
    ! [date_time-dtstep_assim/2,date_time+dtstep_assim/2)

    select case (trim(this_obs_param%descr))

    case ('LaRC_tskin-GOESW')
       MM=00
    case ('LaRC_tskin-GOESE') 
       MM=45
    case ('LaRC_tskin-MET09') 
       MM=00
    case ('LaRC_tskin-FY2E-')
       MM=00
    case ('LaRC_tskin-MTST2')
       MM=30
    case default     
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'unknown obs_param%descr')
    end select
    
    date_time_tmp = date_time    
    
    call augment_date_time( -(dtstep_assim/2 + ts_time_offset), date_time_tmp )
    
    ! identify all files within current assimilation interval
    ! inquire for the file once per hour - will always be at same minutes past hour
    
    N_files=0 
    
    do i=1,(dtstep_assim/3600)
       
       write (YYYYMM, '(i6.6)') date_time_tmp%year*100  + date_time_tmp%month
       write (DDHHMM, '(i6.6)') date_time_tmp%day*10000 + date_time_tmp%hour*100 + MM
       
       tmp_fname=trim(this_obs_param%path) // '/' // YYYYMM(1:4) // &
            '/' // YYYYMM(5:6) // '/' // DDHHMM(1:2) // '/' //  &
	    trim(this_obs_param%name) &
            // YYYYMM // DDHHMM(1:2) // '_' // DDHHMM(3:6) // 'z.nc4'
       
       inquire(file=trim(tmp_fname),exist=ex) 
       
       if (ex) then 
          
          N_files         = N_files + 1
          
          fnames(N_files) = tmp_fname
          
       end if
       
       call augment_date_time( 3600, date_time_tmp )
       
    end do
    
    ! read observations:
    !
    ! 1.) read N_tmp observations and their lat/lon info from file
    ! 2.) get tile number for each obs from lat/lon
    ! 3.) compute super-obs for each tile from all obs w/in that tile
    !     (also eliminate observations that are not in domain)
    ! ----------------------------------------------------------------
    !
    ! 1.) read N_tmp observations and their lat/lon info from file
    
    if (N_files>0) then
       
       call read_LaRC_Tskin_nc4(                          &
            this_obs_param, N_files, fnames(1:N_files),   &
            N_tmp, tmp_lon, tmp_lat, tmp_obs )
       
       if (logit) then
          
          write (logunit,*) 'read_obs_LaRC_Tskin: read ', N_tmp,  &
               ' at date_time = ', date_time
          do i=1,N_files
             write (logunit,*) trim(fnames(i))
          end do
          write (logunit,*) '----------'
          
       end if

    else
       
       N_tmp = 0
       
    end if

    ! 2.) get tile number for each obs from lat/lon

    if (N_tmp>0) then
       
       allocate(tmp_tile_num(N_tmp))
       
       call get_tile_num_for_obs(N_catf, tile_coord_f,               &
            obs2tile_grid_f, tile_grid_g_ESMF,                       &
            N_tile_in_cell_ij, tile_num_in_cell_ij,                  &
            N_tmp, tmp_lat, tmp_lon,                                 &
            this_obs_param,                                          &
            tmp_tile_num )
     

       ! ----------------------------------------------------------------
       !
       ! 3.) compute super-obs for each tile from all obs w/in that tile
       !     (also eliminate observations that are not in domain)
       
       ts_LARC = 0.

       N_obs_in_tile  = 0
       
       do i=1,N_tmp
          
          ind = tmp_tile_num(i)   ! 1<=tmp_tile_num<=N_catf (unless nodata)
          
          if (ind>0) then         ! this step eliminates obs outside domain
             
             ! make sure obs is within allowed range
             
             if ( (min_Tskin<tmp_obs(i)) .and. (tmp_obs(i)<max_Tskin) ) then
                
                ts_LARC(ind) = ts_LARC(ind) + tmp_obs(i)
                
                N_obs_in_tile(ind) = N_obs_in_tile(ind) + 1
                
             end if

          end if
          
       end do
       
       ! normalize
       
       do i=1,N_catf
          
          if (N_obs_in_tile(i)>1) then
             
             ts_LARC(i) = ts_LARC(i)/real(N_obs_in_tile(i))
             
          elseif (N_obs_in_tile(i)==0) then
             
             ts_LARC(i) = this_obs_param%nodata
             
          end if
          
       end do
       
       if (associated(tmp_tile_num)) deallocate(tmp_tile_num)
       
       do i=1,N_catf
          
          std_ts_LARC(i) = this_obs_param%errstd
          
          ! CSD - temporary - only works over Americas
          ! if keep, base on SZA
          
          if ( (date_time_tmp%hour .GT. 2 ) .AND. (date_time_tmp%hour .LT. 14.5 )) then 

             std_ts_LARC(i) = 1.3 ! 1.5
          
          else 
          
             std_ts_LARC(i) = 2.1 ! 2.2
          
          end if
          
          ! CSD  - end temporary. 
          ! --------------------------------
          
       end do
       
       if (any(N_obs_in_tile>0)) then
          
          found_obs = .true.
          
       else 
          
          found_obs = .false.
          
       end if
       
    end if
    
    ! clean up
    
    if (associated(tmp_obs))      deallocate(tmp_obs)
    if (associated(tmp_lon))      deallocate(tmp_lon)
    if (associated(tmp_lat))      deallocate(tmp_lat)
    
  end subroutine read_obs_LaRC_Tskin

  ! ***************************************************************************

  subroutine read_LaRC_Tskin_nc4( &
       this_obs_param, N_files, fnames, N_data, lon, lat, ts_LaRC )
    
    ! read Tskin from LaRC nc4 files 
    !
    ! Apply QC:
    ! Screen longitude to retain obs only from closest GEOsat
    ! Viewing zenith angle (VZA) 
    ! Cloud fraction
    ! Sun zenith angle (SZA) 
    ! 
    ! returns number of data, and pointers to the lon, lat, and data
    ! return ONLY valid data points (ie. excluding no-data-values)
    !
    ! Currently tailored to read in LaRC files that have been reprocessed to replace
    ! integer data with float data (to enable GFIO to be used)
    ! 
    ! If LaRC fixes the files, will need to change: 
    ! if ( nvars .LT 5 ) - this is included as some LaRC files are missing HIRESTSKIN field
    ! Replace lower case variable names with appropriate case
    ! Replace nodata value (hardwired, as cannot read missing_value from file) 
    ! Replace time setting with actual minutes (currently rounded down to nearest hour,
    ! due to bug/assumption in GFIO read var routines). 

    ! DRAPER, June 2011
    
    implicit none
    
    type(obs_param_type), intent(in) :: this_obs_param

    integer, intent(in) :: N_files
    
    character(*), dimension(N_files), intent(in) :: fnames
    
    integer, intent(out) :: N_data
    
    real, dimension(:), pointer :: lon, lat, ts_LaRC  ! output
    
    ! local variables
    
    integer :: i, j, fid, rc
    integer :: x, x_min, x_max, y, y_min, y_max
    integer :: YYYYMMDD, HHMMSS
    integer :: g_nlon, g_nlat, km, lm, nvars, ngatts
    
    real :: nodata_LARC
    
    real, parameter :: tol=0.01

    ! QC
    
    real, parameter :: max_fcld      = 20. ! max total cloud fraction (%)
    real, parameter :: max_vza       = 60. ! max viewing zenith angle
    real, parameter :: min_excl_sza  = 82. ! min of sza exclusion interval
    real, parameter :: max_excl_sza  = 90. ! max of sza exclusion interval

    logical               :: tskin_ok, fcld_ok, sza_ok, vza_ok
    
    real,    dimension(2) :: lon_range, lat_range

    real                  :: dlat, dlon

    logical :: first 
    
    real,    dimension(:,:), allocatable :: tmp_data, ave_data, sum_data
    
    integer, dimension(:,:), allocatable :: cnt_data
    
    real,    dimension(:,:), allocatable :: tmp_vza, tmp_sza, tmp_fcld

    ! ----------------------
    !
    ! variables to fix viewing zenith angle bug in some of the 2012 GOES-East files 
    !  reprocessed by Ben Scarino
    !
    ! the "tmp_goesEast_vza_*" parameters point to a dummy "vza.nc4" file that contains 
    !  the correct vza values (located within the path of the reprocessed GOES-East files)
    
    character( 40), parameter :: tmp_goesEast_vza_dirname  = 'goesEast201205_201304_RM2'
    character( 40), parameter :: tmp_goesEast_vza_fname    = 'int2float/vza.nc4'
        
    integer,        parameter :: tmp_goesEast_vza_YYYYMMDD = 20120629   
    integer,        parameter :: tmp_goesEast_vza_HHMMSS   =   230000   
    
    character(300)            :: tmp_fname
    
    integer                   :: ind, tmp_fid

    character(len=*), parameter :: Iam = 'read_LaRC_Tskin_nc4'
    character(len=400) :: err_msg
    
    ! -------------------------------------------------------------
    
    ! make sure pointers are not allocated or associated
    
    if ( associated(lon) .or. associated(lat) .or. associated(ts_LaRC) ) then
       err_msg = 'output pointers must not be ' //   &
            'associated or allocated on input.'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if
       
    !-----------------------------------------
    ! read data into global arrays, perform QC
    !-----------------------------------------

    first = .true.
    
    do j=1,N_files
       
       if (logit) write(logunit,'(400A)') 'reading LaRC Tskin obs from ', trim(fnames(j))

       call Gfio_Open ( fnames(j), 1, fid, rc )
       
       if (rc<0) then
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'Error opening gfio file')
       end if
       
       ! temporary catch for files missing HIRESTSKIN (LaRC will fix this) 
       
       call GFIO_DimInquire (fid,g_nlon,g_nlat,km,lm,nvars,ngatts,rc)
       
       dlon=360./real(g_nlon  )
       dlat=180./real(g_nlat-1) 
       
       if (rc<0) then
          err_msg = 'DimInquire error, reading gfio file'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       end if
       
       !if (nvars .LT. 24) then  (for original LaRC files) 
       
       if (nvars .LT. 5) then ! reprocessed files have only 5 variables
          
          write (logunit,*) 'CSD_LaRC file missing a variable ', fnames(j)
          
       else 
          
          if (first) then
             
             ! Attribute cannot be read from LaRC (or reprocessed)  files
             ! no idea why this is not working. ncdump shows attribute is in file
             ! call GFIO_GetRealAtt ( fid, 'missing_value', 1, nodata_LARC, rc )
             !if (rc<0)  call stop_it('Get attribute error, reading nodata from gfio file')
             
             nodata_LARC=-9.99e33 ! For reprocessed files only!!! LaRC use different value
             
             write(logunit,*) &
                  'No-data-value manually set for reprocessed files: ', nodata_LARC
             
             ! get dimensions of grid and allocate temporary arrays
             
             allocate(tmp_data(g_nlon, g_nlat)) 
             allocate(ave_data(g_nlon, g_nlat)) 
             allocate(sum_data(g_nlon, g_nlat)) 
             allocate(cnt_data(g_nlon, g_nlat)) 
             allocate(tmp_vza( g_nlon, g_nlat)) 
             allocate(tmp_sza( g_nlon, g_nlat)) 
             allocate(tmp_fcld(g_nlon, g_nlat)) 
             
             sum_data=0
             cnt_data=0
             
             ! get dimensions of subgrid containing data for this disk

             lat_range=(/-52.0,52.0/)  ! maximum range is +/-52.0 for VZA<60
             
             ! specify boundary for min and max lon (select disk with lowest VZA) 
             
             select case (trim(this_obs_param%descr))
                
             case ('LaRC_tskin-GOESW')
                lon_range=(/-175.   ,-105.   /)   
             case ('LaRC_tskin-GOESE') 
                lon_range=(/-105.   , -36.875/) 
             case ('LaRC_tskin-MET09') 
                lon_range=(/ -36.875,  54.   /) 
             case ('LaRC_tskin-FY2E-')
                ! bounds will not change if not using FY2, as FY2 eastern hemisphere is missing
                lon_range=(/  54.   ,  90.   /)
             case ('LaRC_tskin-MTST2')
                lon_range=(/  90.   , 180.   /)   ! avoid crossing the dateline
             case default     
                err_msg = 'unknown obs_param%descr'
                call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
             end select

             
             ! find index of smallest lon >  min_lon and of largest lon <= max_lon
             
             x_min=floor( (minval(lon_range)-(-180.))/dlon ) + 2
             x_max=floor( (maxval(lon_range)-(-180.))/dlon ) + 1
             
             ! find index of smallest lat >= min_lat and of largest lat <= max_lat
             
             y_min=floor( (lat_range(1)-(-90.))/dlat ) + 1
             y_max=floor( (lat_range(2)-(-90.))/dlat ) + 1
             
             first = .false. 
             
          endif ! first
          
          ! cannot use actual time, as obs files are rounded to nearest hour
          
          ! ORIGINAL LaRC FILES 
          ! -define time as "minutes since YYYYMMDD, HHMM", and have time=0
          ! read(fnames(j)(len_trim(fnames(j))-8:len_trim(fnames(j))-5),'(i4)') HHMMSS
          ! HHMMSS=HHMMSS*100 ! add seconds
          
          ! lat4d.sh REPROCESSED FILES  
          ! -define time as "hours since YYYYMMDD, HH", and have time=MM/60
          ! The GFIO routine getbegdatetime calculates the time increment in a file by 
          ! reading in first two values
          ! If there is only one time value in the file, the second read (line 240) fails, 
          ! and incSecs=1
          ! This results in TimeIndex in GFIO_GetVar= (MM in seconds)  (rather than 1) 
          ! (in summary, getbegdatetime assumes that if there are not multiple times in 
          ! a file, time must equal 0
          ! which it does not for reprocessed LaRC files)  
          ! Get around this by specifying MM=0 regardless of actual time 
          
          read(fnames(j)(len_trim(fnames(j)) -8:len_trim(fnames(j))-7),'(i2)') HHMMSS
          
          HHMMSS=HHMMSS*10000 ! add seconds, assume minutes are zero
          
          read(fnames(j)(len_trim(fnames(j))-17:len_trim(fnames(j))-9),'(i8)') YYYYMMDD
          

          ! read HIRESTSKIN

          call GFIO_GetVar( fid,'hirestskin',                          &
               YYYYMMDD, HHMMSS, g_nlon, g_nlat,                       &
               0, 1, tmp_data(:,:), rc )
          if (rc<0) then
             err_msg = 'GetVar error, reading hirestskin from gfio file'
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          end if
          
          ! Viewing zenith angle (VZA) 

          call GFIO_GetVar( fid,'vza',                                 &
               YYYYMMDD, HHMMSS, g_nlon, g_nlat,                       &
               0, 1, tmp_vza, rc )
          if (rc<0) then
             err_msg = 'GetVar error, reading vza from gfio file'
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          end if
          
          ! GOES-East VZA for end Sep, start Oct 2012 are incorrect in the files 
          !  reprocessed by Ben Scarino, replace VZA with that from a hard-coded file
          
          ind = index(fnames(j), trim(tmp_goesEast_vza_dirname))
          
          if (ind/=0) then

             ! extract path to replacement vza file from "fnames(j)"
             ! (=fnames(j) up to and including "tmp_goesEast_vza_dirname")
             
             tmp_fname = fnames(j)(1:ind+len_trim(tmp_goesEast_vza_dirname)-1)
             
             ! append "tmp_goesEast_vza_fname"
             
             tmp_fname = trim(tmp_fname) // '/' // trim(tmp_goesEast_vza_fname)
             
             call Gfio_Open (tmp_fname, 1, tmp_fid, rc )
             
             if (rc<0) then
                err_msg = 'Error opening gfio file'
                call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
             end if
             
             ! read replacement vza

             call GFIO_GetVar( tmp_fid,'vza',                                         &
                  tmp_goesEast_vza_YYYYMMDD, tmp_goesEast_vza_HHMMSS, g_nlon, g_nlat, &
                  0, 1, tmp_vza, rc )
             if (rc<0) then
                err_msg = 'GetVar error, reading vza from gfio file (2)'
                call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
             end if
             
             call GFIO_Close ( tmp_fid, rc )
             
          end if

          
          ! Sun zenith angle (SZA) 

          call GFIO_GetVar( fid,'sza',                                 &
               YYYYMMDD, HHMMSS, g_nlon, g_nlat,                       &
               0, 1, tmp_sza, rc )
          if (rc<0) then
             err_msg = 'GetVar error, reading sza from gfio file'
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          end if
          

          ! Cloud fraction (FCLD), level 1 is total cloud

          call GFIO_GetVar( fid,'fcld',                                &
               YYYYMMDD, HHMMSS, g_nlon, g_nlat,                       &
               1, 1, tmp_fcld, rc )
          if (rc<0) then
             err_msg = 'GetVar error, reading fcld from gfio file'
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          end if

          ! calculate mean of all data that passes QC
          
          do x=x_min, x_max
             
             do y=y_min, y_max
	    	
                ! Tskin must not be no-data-value
                
                tskin_ok = (abs(tmp_data(x,y) - nodata_LARC) .GE. tol)
                
                ! fcld must not be no-data-value; fcld<=max_cld

                fcld_ok =                                                               &
                     (tmp_fcld(x,y) .LE. max_fcld)              .AND.                   &
                     (abs(tmp_fcld(x,y)-nodata_LARC) .GT. tol)

                ! sza must not be no-data-value; sza<=min_excl_sza; sza>=max_excl_sza
                
                sza_ok =                                                                &
                     (                                                                  &
                     (tmp_sza(x,y) .LE. min_excl_sza)  .OR.                             &
                     (tmp_sza(x,y) .GE. max_excl_sza)                                   &
                     )                                          .AND.                   &
                     (abs(tmp_sza(x,y)-nodata_LARC) .GT. tol)           

                ! vza must not be no-data-value; vza<=vza_max
                
                vza_ok =                                                                &
                     (tmp_vza( x,y) .LE. max_vza)               .AND.                   &
                     (abs(tmp_vza( x,y)-nodata_LARC) .GT. tol)
                
                
                if (tskin_ok .and. fcld_ok .and. sza_ok .and. vza_ok ) then
                   
                   sum_data(x,y) =sum_data(x,y) + tmp_data(x,y)
                   
                   cnt_data(x,y) = cnt_data(x,y)+1
                   
                end if
                
             end do
          end do
          
       end if  ! nvars 
       
       call GFIO_Close ( fid, rc )
       
    end do  ! N_files
    
    
    if ( .not. first) then 
       
       ! only calc averages if found file with HIRESTSKIN - temporary for incomplete files
       
       ! calculate average over appropriate lat/lon range, and count locations with data
       
       N_data=0 
       
       do x=x_min, x_max
          do y=y_min, y_max
             if(cnt_data(x,y)>0) then 
                ave_data(x,y)=sum_data(x,y)/cnt_data(x,y) 	
                N_data=N_data+1
             else
                ave_data(x,y)=nodata_LARC
             endif
          enddo
       enddo
       
       ! allocate pointers for return vectors (must be deallocated outside this subroutine!)
       
       allocate(lon(    N_data))
       allocate(lat(    N_data))
       allocate(ts_LaRC(N_data))
       
       ! pass return data into vectors 
       
       i=1
       do x=x_min, x_max
          do y=y_min, y_max
             if ( abs(ave_data(x,y)-nodata_LARC) .GT. tol ) then 
                ts_LaRC(i)=ave_data(x,y) 
                lon(i)=(x-1)*dlon -180.
                lat(i)=(y-1)*dlat - 90. 
                i=i+1
             endif
          enddo
       enddo
       
       ! clean up 
       
       deallocate(tmp_data) 
       deallocate(sum_data) 
       deallocate(cnt_data) 
       deallocate(ave_data) 
       deallocate(tmp_vza) 
       deallocate(tmp_sza) 
       deallocate(tmp_fcld) 
       
    else
       
       N_data=0
       
       ! OK not to allocate pointers for data?

    endif
    
  end subroutine read_LaRC_Tskin_nc4

  ! *****************************************************************
    
  subroutine read_obs_RedArkOSSE_sm(                               &
       date_time, N_catf, tile_coord_f, this_obs_param,            &
       found_obs, RedArkOSSE_sm, std_RedArkOSSE_sm )
    
    ! Read observations of surface soil moisture from Wade Crow's
    ! synthetic RedArk OSSE 36km soil moisture files.
    ! Set flag "found_obs" to true if observations are available 
    !  for assimilation.
    !
    ! If there are N > 1 observations in a given tile,
    !  a "super-observation" is computed by averaging the N observations.
    !
    ! inputs to this subroutine:
    !  date_time = current model date and time 
    !  N_catf    = number of catchments in domain
    !
    ! reichle, 25 May 2006
    ! reichle, 26 Sep 2006 - added iostat to open statement
    !
    ! --------------------------------------------------------------------
    
    implicit none
    
    ! inputs:
    
    type(date_time_type), intent(in) :: date_time
    
    integer, intent(in) :: N_catf
    
    type(tile_coord_type), dimension(:), pointer :: tile_coord_f  ! input
    
    type(obs_param_type), intent(in) :: this_obs_param
    
    ! outputs:
    
    real,    intent(out), dimension(N_catf) :: RedArkOSSE_sm
    real,    intent(out), dimension(N_catf) :: std_RedArkOSSE_sm
    logical, intent(out)                    :: found_obs
    
    ! ---------------
    
    ! locals

    ! RedArkOSSE synthetic soil moisture obs at 36km are available once a day.
    !
    ! Mapping of the 36km retrievals to catchment/tile space is precomputed
    ! and stored in p2t_nearest.dat and t2p_nearest.dat
    
    integer, parameter :: N_p2t = 1120  ! # of 36 km pixels
    integer, parameter :: N_t2p =   69  ! # of tiles that need "duplicated" obs
    
    integer, parameter :: HH_obs = 21  ! obs hour of day (UTC) = 3pm CST
    
    ! initial QC parameters

    real,    parameter :: obs_min  = 0.0  ! min allowed obs
    real,    parameter :: obs_max  = 0.45 ! max allowed obs
    real,    parameter :: opac_max = 0.3  ! max allowed vegetation opacity 
    
    integer, parameter :: qc_failed_obs = -888.
    
    integer, dimension(N_p2t)   :: p2t
    integer, dimension(N_t2p,2) :: t2p
    
    character(3)   :: DDD
    character(4)   :: YYYY
    character(300) :: tmpfname
    
    integer :: i, j, ind, N_tmp, tmp_tile_id, istat
    
    real :: tmp_real, tmp_opac
    
    real,    dimension(:), allocatable :: tmp_obs
    integer, dimension(:), allocatable :: tmp_tile_num
    
    integer, dimension(N_catf) :: N_obs_in_tile    

    character(len=*), parameter :: Iam = 'read_obs_RedArkOSSE_sm'
    character(len=400) :: err_msg

    ! -------------------------------------------------------------------
    
    ! initialize
    
    found_obs = .false.
    
    ! obs are available only once per day
    ! (hard-coded b/c time-of-day is not clear from filename)
    
    if (date_time%hour == HH_obs) then
       
       ! read observations:
       !
       ! 1.) read observations, p2t, and t2p from files
       ! 2.) for each observation determine tile_num ("p2t")
       ! 3.) duplicate observations for tiles that are not covered yet ("t2p")
       ! 4.) compute super-obs for each tile from all obs w/in that tile
       !
       ! ----------------------------------------------------------------
       
       ! 1.) a) read obs
       
       write (YYYY,'(i4.4)') date_time%year
       write (DDD, '(i3.3)') date_time%dofyr
       
       tmpfname =  trim(this_obs_param%path) // '/' // YYYY // &
            '/' // trim(this_obs_param%name) // YYYY // '.' // DDD
       
       open(10, file=tmpfname, form='formatted', action='read', iostat=istat)
       
       if (istat==0) then
          
          N_tmp = N_p2t + N_t2p
          
          allocate(tmp_obs(N_tmp))
          allocate(tmp_tile_num(N_tmp))
          
          do i=1,N_p2t
             
             read(10,*) tmp_real, tmp_opac
             
             tmp_obs(i) = tmp_real/100.     ! unit conversion 
             
             ! initial QC
             
             if ( (tmp_opac   > opac_max)     .or.            &
                  (tmp_obs(i) > obs_max)      .or.            &
                  (tmp_obs(i) < obs_min)    )        then
                
                tmp_obs(i) = qc_failed_obs
                
             end if
             
          end do
          
          close(10,status='keep')
          
          ! 1.) b) read p2t
          
          tmpfname =  trim(this_obs_param%path) // '/p2t_nearest.dat'
          
          open(10, file=tmpfname, form='formatted', action='read')
          
          do i=1,N_p2t
             
             read(10,*) p2t(i), tmp_tile_id  ! col 1: tile_num, col 2: tile_id
             
             ! check tile_id for consistency
             
             if (p2t(i)>0) then           ! if statement added 1 May 2007, reichle
                if (tmp_tile_id/=tile_coord_f(p2t(i))%tile_id) then
                   
                   !write (logunit,*) 'read_obs_RedArkOSSE(): something is wrong (p2t)'
                   !!!write (logunit,*) i, p2t(i), tmp_tile_id, tile_coord_f(p2t(i))%tile_id
                   !stop

                   err_msg = 'something is wrong (p2t)'
                   call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
                   
                end if
             end if
             
          end do
          
          close(10,status='keep')
          
          ! 1.) c) read t2p
          
          tmpfname =  trim(this_obs_param%path) // '/t2p_nearest.dat'
          
          open(10, file=tmpfname, form='formatted', action='read')
          
          do i=1,N_t2p
             
             read(10,*) t2p(i,1:2), tmp_tile_id  ! pixel_num, tile_num, tile_id
             
             if (tmp_tile_id/=tile_coord_f(t2p(i,2))%tile_id) then
                err_msg = 'something is wrong (t2p)'
                call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
             end if
                
             !write (logunit,*) 'read_obs_RedArkOSSE(): something is wrong (t2p)'
             !stop
             !
             !end if
             
          end do
          
          close(10,status='keep')
          
          ! -----------------------
          !
          ! 2.) for each observation determine tile_num ("p2t")
          
          do i=1,N_p2t
             
             tmp_tile_num(i) = p2t(i)
             
          end do
          
          ! -----------------------
          !
          ! 3.) duplicate observations for tiles not covered yet ("t2p")
          
          do i=1,N_t2p
             
             j = i + N_p2t
             
             tmp_obs(     j) = tmp_obs(t2p(i,1))
             
             tmp_tile_num(j) =         t2p(i,2)
             
          end do
          
          
          ! ------------------------
          !
          ! 4.) compute super-obs for each tile from all obs w/in that tile
          !     (also eliminate observations that are not in domain)
          
          RedArkOSSE_sm = 0.
          N_obs_in_tile = 0
          
          do i=1,N_tmp
             
             ind = tmp_tile_num(i)   ! 1<=tmp_tile_num<=N_catf (unless nodata)
             
             if (ind>0) then         ! this step eliminates obs outside domain
                
                if (tmp_obs(i)>0.) then   ! this step eliminates no-data
                   
                   RedArkOSSE_sm(ind) = RedArkOSSE_sm(ind) + tmp_obs(i)
                   
                   N_obs_in_tile(ind) = N_obs_in_tile(ind) + 1
                   
                end if
                
             end if
             
          end do
          
          ! normalize
          
          do i=1,N_catf
             
             if (N_obs_in_tile(i)>1) then
                
                RedArkOSSE_sm(i) = RedArkOSSE_sm(i)/real(N_obs_in_tile(i))
                
             elseif (N_obs_in_tile(i)==0) then
                
                RedArkOSSE_sm(i) = this_obs_param%nodata
                
             end if
             
          end do
          
          ! --------------------------------
          
          ! set observation error standard deviation
          
          do i=1,N_catf
             std_RedArkOSSE_sm(i) = this_obs_param%errstd
          end do
          
          ! --------------------------------
          
          if (any(N_obs_in_tile>0)) then
             
             found_obs = .true.
             
          else 
             
             found_obs = .false.
             
          end if
          
       end if   ! istat==0
       
       ! clean up
       
       if (allocated(tmp_tile_num)) deallocate(tmp_tile_num)
       if (allocated(tmp_obs))      deallocate(tmp_obs)
       
    end if
    
  end subroutine read_obs_RedArkOSSE_sm
  
  ! *******************************************************************
  
  subroutine read_obs_RedArkOSSE_CLSMsynthSM( date_time, N_catf,       &
       this_obs_param,                                                 &
       found_obs, RedArkOSSE_CLSMsynthSM, std_RedArkOSSE_CLSMsynthSM )
    
    ! Read synthetic observations of surface soil moisture from CLSM
    ! RedArkOSSE integration (generated in matlab from innov output with 
    ! get_RedArk_CLSM_synth_retrievals.m)
    !
    ! synthetic RedArk OSSE 36km soil moisture files.
    ! Set flag "found_obs" to true if observations are available 
    !  for assimilation.
    !
    ! inputs to this subroutine:
    !  date_time = current model date and time 
    !  N_catf    = number of catchments in domain
    !
    ! reichle, 16 Feb 2006
    ! reichle,  5 Apr 2007 - use obs std from default nml input 
    !                        (instead of reading from file)
    !
    ! --------------------------------------------------------------------
    
    implicit none
    
    ! inputs:
    
    type(date_time_type), intent(in) :: date_time
    
    integer, intent(in) :: N_catf
    
    type(obs_param_type), intent(in) :: this_obs_param
    
    ! outputs:
    
    real,    intent(out), dimension(N_catf) :: RedArkOSSE_CLSMsynthSM
    real,    intent(out), dimension(N_catf) :: std_RedArkOSSE_CLSMsynthSM
    logical, intent(out)                    :: found_obs
    
    ! ---------------
    
    ! locals

    ! RedArkOSSE CLSM synthetic soil moisture obs are available once a day.
    
    integer, parameter :: HH_obs = 21  ! obs hour of day (UTC) = 3pm CST
    
    real,    parameter :: nodata = -9999.
    
    ! initial QC parameters
    
    real,    parameter :: obs_min  = 0.0  ! min allowed obs
    real,    parameter :: obs_max  = 0.5  ! max allowed obs
    
    character(2)   :: MM, DD
    character(4)   :: YYYY, HHMM
    character(300) :: tmpfname
    
    integer :: i, N_tmp, istat, tmp_tilenum
    
    real :: tmp_obs, tmp_obs_std
    
    ! -------------------------------------------------------------------
    
    ! initialize
    
    found_obs = .false.
    
    ! obs are available only once per day
    ! (hard-coded b/c time-of-day is not very clear in RedArkOSSE
    
    if (date_time%hour == HH_obs) then
       
       write (YYYY,'(i4.4)') date_time%year
       write (MM,  '(i2.2)') date_time%month
       write (DD,  '(i2.2)') date_time%day
       write (HHMM,'(i4.4)') 100*HH_obs
       
       tmpfname =  trim(this_obs_param%path) // '/Y' // YYYY // '/M' // MM // &
            '/' // trim(this_obs_param%name) // YYYY // MM // DD // '_' // HHMM
       
       open(10, file=tmpfname, form='formatted', action='read', iostat=istat)
       
       if (istat==0) then
          
          read(10,*) N_tmp
          read(10,*) ! tmp_obs_std

          ! do NOT use obs std from file 
          ! (s.t. "wrong" obs std can be specified conveniently in nml file)
          ! reichle, 5 Apr 2007
          
          tmp_obs_std = this_obs_param%errstd
          
          RedArkOSSE_CLSMsynthSM(    1:N_catf) = nodata
          std_RedArkOSSE_CLSMsynthSM(1:N_catf) = tmp_obs_std
          
          do i=1,N_tmp
             
             read(10,*) tmp_tilenum, tmp_obs
             
             ! initial QC
             
             tmp_obs = min( obs_max, tmp_obs )
             tmp_obs = max( obs_min, tmp_obs )
             
             RedArkOSSE_CLSMsynthSM( tmp_tilenum ) = tmp_obs
             
          end do
          
          close(10,status='keep')
          
          found_obs = .true.
          
       end if   ! istat==0
       
    end if
    
  end subroutine read_obs_RedArkOSSE_CLSMsynthSM

  ! *****************************************************************
  
  subroutine read_obs_VivianaOK_CLSMsynthSM( date_time, N_catf,      &
       this_obs_param,                                               &
       found_obs, VivianaOK_CLSMsynthSM, std_VivianaOK_CLSMsynthSM )
    
    ! Read synthetic observations of surface soil moisture from CLSM
    ! integration over Viviana's OK domain 
    !
    ! Set flag "found_obs" to true if observations are available 
    !  for assimilation.
    !
    ! inputs to this subroutine:
    !  date_time = current model date and time 
    !  N_catf    = number of catchments in domain
    !
    ! vmaggion + reichle,  4 Aug 2008:
    !    adapted from read_obs_RedArkOSSE_CLSMsynthSM
    !    use obs std from default nml input (instead of reading from file)
    !
    ! --------------------------------------------------------------------
    
    implicit none
    
    ! inputs:
    
    type(date_time_type), intent(in) :: date_time
    
    integer, intent(in) :: N_catf
    
    type(obs_param_type), intent(in) :: this_obs_param
    
    ! outputs:
    
    real,    intent(out), dimension(N_catf) :: VivianaOK_CLSMsynthSM
    real,    intent(out), dimension(N_catf) :: std_VivianaOK_CLSMsynthSM
    logical, intent(out)                    :: found_obs
    
    ! ---------------
    
    ! locals

    ! VivianaOK CLSM synthetic soil moisture obs are available once a day.
    
    integer, parameter :: HH_obs = 12  ! obs hour of day (UTC) = 6am CST
    
    real,    parameter :: nodata = -9999.
    
    ! initial QC parameters
    
    real,    parameter :: obs_min  = 0.0  ! min allowed obs
    real,    parameter :: obs_max  = 0.5  ! max allowed obs
    
    character(2)   :: MM, DD, HH
    character(4)   :: YYYY
    character(300) :: tmpfname
    
    integer :: i, istat
    
    real :: tmp_obs, tmp_obs_std
    
    ! -------------------------------------------------------------------
    
    ! initialize
    
    found_obs = .false.
    
    ! obs are available only once per day
    ! (hard-coded b/c time-of-day is not very clear in VivianaOK
    
    if (date_time%hour == HH_obs) then
       
       write (YYYY,'(i4.4)') date_time%year
       write (MM,  '(i2.2)') date_time%month
       write (DD,  '(i2.2)') date_time%day
       write (HH,  '(i2.2)') HH_obs
       
       tmpfname =  trim(this_obs_param%path) // '/' // &
            trim(this_obs_param%name) // YYYY // MM // DD // '_' // HH // 'z.txt'
       
       open(10, file=tmpfname, form='formatted', action='read', iostat=istat)
       
       if (istat==0) then
          
          ! do NOT use obs std from file 
          ! (s.t. "wrong" obs std can be specified conveniently in nml file)
          
          tmp_obs_std = this_obs_param%errstd
          
          VivianaOK_CLSMsynthSM(    1:N_catf) = nodata
          std_VivianaOK_CLSMsynthSM(1:N_catf) = tmp_obs_std
          
          do i=1,N_catf
             
             read(10,*) tmp_obs
             
             ! initial QC
             
             tmp_obs = min( obs_max, tmp_obs )
             tmp_obs = max( obs_min, tmp_obs )
             
             VivianaOK_CLSMsynthSM(i) = tmp_obs
             
             if (abs(tmp_obs-nodata)>1e-4)  found_obs = .true.
             
          end do
          
          close(10,status='keep')
          
       end if   ! istat==0
       
    end if
    
  end subroutine read_obs_VivianaOK_CLSMsynthSM

  ! *****************************************************************
  
  subroutine read_obs_RedArkOSSE_truth(                             &
       date_time, N_catf, this_obs_param,                           &
       found_obs, RedArkOSSE_truth, std_RedArkOSSE_truth )
    
    ! Read "observations" of true surface soil moisture from Wade Crow's
    ! truth soil moisture in CLSM catchment space. 
    ! Set flag "found_obs" to true if observations are available 
    !  for assimilation.
    !
    ! inputs to this subroutine:
    !  date_time = current model date and time 
    !  N_catf    = number of catchments in domain
    !
    ! reichle, 18 Sep 2006
    !
    ! --------------------------------------------------------------------
    
    implicit none
    
    ! inputs:
    
    type(date_time_type), intent(in) :: date_time
    
    integer, intent(in) :: N_catf
    
    type(obs_param_type), intent(in) :: this_obs_param
    
    ! outputs:
    
    real,    intent(out), dimension(N_catf) :: RedArkOSSE_truth
    real,    intent(out), dimension(N_catf) :: std_RedArkOSSE_truth
    logical, intent(out)                    :: found_obs
    
    ! ---------------
    
    ! locals

    ! RedArkOSSE soil moisture truth available once a day.
    !
    ! Truth is stored directly in Catchment space
    
    integer, parameter :: HH_obs = 21  ! obs hour of day (UTC) = 3pm CST
    
    character(2), parameter   :: HH = '15'    ! might be CST???
    
    character(3)   :: DDD
    character(4)   :: YYYY
    character(300) :: tmpfname
    
    integer :: i, istat
    
    real :: tmp_real
    
    ! -------------------------------------------------------------------
    
    ! initialize
    
    found_obs = .false.
    
    ! obs are available only once per day
    ! (hard-coded b/c time-of-day is not clear from filename)
    
    if (date_time%hour == HH_obs) then
       
       ! read observations from file
    
       write (YYYY,'(i4.4)') date_time%year
       write (DDD, '(i3.3)') date_time%dofyr
       
       ! file name
       
       tmpfname =  trim(this_obs_param%path) // '/' // YYYY // &
            '/' // trim(this_obs_param%name) // YYYY // '.' // DDD // '.' // HH
       
       ! open file and read obs if available
       
       open(10, file=tmpfname, form='formatted', action='read', iostat=istat)
       
       if (istat==0) then
          
          do i=1,N_catf
             
             read(10,*) tmp_real
             
             RedArkOSSE_truth(i) = tmp_real/100.     ! unit conversion 
             
          end do
          
          close(10,status='keep')
          
          ! set observation error standard deviation
          
          do i=1,N_catf
             std_RedArkOSSE_truth(i) = this_obs_param%errstd
          end do
          
          found_obs = .true.
          
       end if
    end if

  end subroutine read_obs_RedArkOSSE_truth

  ! *****************************************************************
  
  subroutine read_obs_isccp_tskin_gswp2_v1(                        &
       date_time, N_catf, tile_coord_f,                            &
       obs2tile_grid_f, tile_grid_g_ESMF,                          &
       N_tile_in_cell_ij, tile_num_in_cell_ij,                     &
       this_obs_param,                                             &
       found_obs, isccp_tskin_gswp2_v1, std_isccp_tskin_gswp2_v1 )
    
    ! Read observations of land skin temperature from ISCCP data
    ! produced by Sarith on GSWP-2 grid
    ! Set flag "found_obs" to true if observations are available 
    !  for assimilation.
    !
    ! If there are N > 1 observations in a given tile,
    ! a "super-observation" is computed by averaging the N observations
    !
    ! inputs to this subroutine:
    !  date_time = current model date and time 
    !  N_catf    = number of catchments in domain
    !
    ! reichle, 26 Sep 2005
    !
    ! --------------------------------------------------------------------
        
    implicit none
    
    ! inputs:
    
    type(date_time_type), intent(in) :: date_time
    
    integer, intent(in) :: N_catf
    
    type(tile_coord_type), dimension(:), pointer :: tile_coord_f  ! input
    
    type(grid_def_type), intent(in) :: obs2tile_grid_f

    type(ESMF_Grid),     intent(in) :: tile_grid_g_ESMF   ! needed for obs-to-tile mapping in cube-sphere tile space
    
    integer, dimension(obs2tile_grid_f%N_lon,obs2tile_grid_f%N_lat), intent(in) :: &
         N_tile_in_cell_ij
    
    integer, dimension(:,:,:), pointer :: tile_num_in_cell_ij   ! input

    type(obs_param_type), intent(in) :: this_obs_param
    
    ! outputs:
    
    real,    intent(out), dimension(N_catf) :: isccp_tskin_gswp2_v1
    real,    intent(out), dimension(N_catf) :: std_isccp_tskin_gswp2_v1
    logical, intent(out)                    :: found_obs
    
    ! ---------------
    
    ! locals
    
    integer, parameter :: N_gswp2_compressed = 15238
    
    ! land_i_gswp2 and land_j_gswp2 as stored in 
    ! ISCCP_Tskin_GSWP2_grid_V1 files (by Sarith) follow the GSWP2 convention
    ! for grid orientation, that is counting from north-to-south
    ! and from west-to-east

    real, parameter :: minlon_gswp2 = -180.5
    real, parameter :: maxlat_gswp2 =   90.5
    
    real, parameter :: dx_gswp2 = 1.
    real, parameter :: dy_gswp2 = 1.

    ! parameters for initial quality control and no-data-value treatment
    
    real,    parameter :: tskin_min = 200.
    real,    parameter :: tskin_max = 400.
    
    ! ISCCP_Tskin_GSWP2_grid_V1 files are available every 3h
    
    character(2)   :: HH
    character(4)   :: YYYY, MMDD
    character(300) :: fname
    
    integer :: i, j, ind, istat, N_tmp
    
    real    :: tsclr
    
    integer :: land_i_gswp2, land_j_gswp2
    
    integer, dimension(N_gswp2_compressed) :: tmp_tile_num
    
    real,    dimension(N_gswp2_compressed) :: tmp_obs, tmp_lat, tmp_lon
    
    integer, dimension(N_catf) :: N_obs_in_tile    
    
    ! -------------------------------------------------------------------
    
    ! initialize
    
    found_obs = .false.

    ! assemble file name
    
    write (YYYY,'(i4.4)') date_time%year
    write (MMDD,'(i4.4)') date_time%month*100 + date_time%day
    write (HH,  '(i2.2)') date_time%hour
    
    fname = trim(this_obs_param%path) // '/' // '/Y' // YYYY // &
         '/M' // MMDD(1:2) // '/' // trim(this_obs_param%name) &
         // YYYY // MMDD // '_' // HH // 'z.bin'
    
    open(10, file=fname, form='unformatted', convert='big_endian', &
         action='read', status='old', iostat=istat)
    
    ! read observations:
    !
    ! 1.) read N_tmp observations and their lat/lon info from file
    ! 2.) for each observation
    !     a) determine grid cell that contains lat/lon
    !     b) determine tile within grid cell that contains lat/lon
    ! 3.) compute super-obs for each tile from all obs w/in that tile
    !
    ! ----------------------------------------------------------------
    !
    ! 1.) read N_tmp observations and their lat/lon info from file
    
    if (istat==0) then
       
       j = 0
       
       do i=1,N_gswp2_compressed
          
          read (10) land_i_gswp2, land_j_gswp2, tsclr
          
          ! eliminate no-data-values (specify range of acceptable tskin)
          
          if ( (tsclr>tskin_min) .and.         &  
               (tsclr<tskin_max)       ) then     
             
             j=j+1
             
             ! land_i_gswp2 and land_j_gswp2 as stored in 
             ! ISCCP_Tskin_GSWP2_grid_V1 files (by Sarith) follow 
             ! the GSWP2 convention for grid orientation, that is counting 
             ! from north-to-south and from west-to-east
     
             tmp_obs(j) = tsclr
             tmp_lon(j) = minlon_gswp2 + land_i_gswp2*dx_gswp2 
             tmp_lat(j) = maxlat_gswp2 - land_j_gswp2*dy_gswp2 
             
          end if
          
       end do
       
       N_tmp = j
       
       close (10, status='keep')
       
       if (logit) write (logunit,*) 'read_obs_isccp_tskin_gswp2_v1: read ', N_tmp,  &
            ' at date_time = ', date_time, ' from ', trim(fname)
       
    else
       
       N_tmp = 0
       
    end if
        
    ! ----------------------------------------------------------------
    !
    ! 2.) for each observation
    !     a) determine grid cell that contains lat/lon
    !     b) determine tile within grid cell that contains lat/lon
    
    if (N_tmp>0) then
       
       call get_tile_num_for_obs(N_catf, tile_coord_f,               &
            obs2tile_grid_f, tile_grid_g_ESMF,                       &
            N_tile_in_cell_ij, tile_num_in_cell_ij,                  &
            N_tmp, tmp_lat(1:N_tmp), tmp_lon(1:N_tmp),               &
            this_obs_param,                                          &
            tmp_tile_num(1:N_tmp) )
       
       ! ----------------------------------------------------------------
       !
       ! 3.) compute super-obs for each tile from all obs w/in that tile
       !     (also eliminate observations that are not in domain)
       
       isccp_tskin_gswp2_v1 = 0.
       N_obs_in_tile  = 0
       
       do i=1,N_tmp
          
          ind = tmp_tile_num(i)   ! 1<=tmp_tile_num<=N_catf (unless nodata)
          
          if (ind>0) then         ! this step eliminates obs outside domain
             
             isccp_tskin_gswp2_v1(ind) = isccp_tskin_gswp2_v1(ind) + tmp_obs(i)
             
             N_obs_in_tile(ind) = N_obs_in_tile(ind) + 1
             
          end if
          
       end do
       
       ! normalize
       
       do i=1,N_catf
          
          if (N_obs_in_tile(i)>1) then
             
             isccp_tskin_gswp2_v1(i) = &
                  isccp_tskin_gswp2_v1(i)/real(N_obs_in_tile(i))
             
          elseif (N_obs_in_tile(i)==0) then
             
             isccp_tskin_gswp2_v1(i) = this_obs_param%nodata
             
          end if
          
       end do
       
       
       ! --------------------------------
       
       ! set observation error standard deviation
       
       do i=1,N_catf
          std_isccp_tskin_gswp2_v1(i) = this_obs_param%errstd
       end do
       
       ! --------------------------------
       
       if (any(N_obs_in_tile>0)) then
          
          found_obs = .true.
          
       else 
          
          found_obs = .false.
          
       end if
       
    end if
    
  end subroutine read_obs_isccp_tskin_gswp2_v1
  
  ! *****************************************************************
  
  subroutine read_obs_isccp_tskin_ceop3n4(                       &
       date_time, N_catf, tile_coord_f,                          &
       this_obs_param,                                           &
       found_obs, isccp_tskin_gswp2_v1, std_isccp_tskin_gswp2_v1 )
    
    ! *** ONLY for "CEOP3n4_by_tile_FV_144x91" domain ***
    !
    ! Read observations of land skin temperature from ISCCP data
    ! produced by Sarith on GSWP-2 grid 
    ! Set flag "found_obs" to true if observations are available 
    !  for assimilation (even if only "nodata" values in file...).
    !
    ! inputs to this subroutine:
    !  date_time = current model date and time 
    !  N_catf    = number of catchments in domain
    !
    ! reichle, 27 Jan 2009
    !
    ! --------------------------------------------------------------------
        
    implicit none
    
    ! inputs:
    
    type(date_time_type), intent(in) :: date_time
    
    integer, intent(in) :: N_catf
    
    type(tile_coord_type), dimension(:), pointer :: tile_coord_f  ! input
    
    type(obs_param_type), intent(in) :: this_obs_param
    
    ! outputs:
    
    real,    intent(out), dimension(N_catf) :: isccp_tskin_gswp2_v1
    real,    intent(out), dimension(N_catf) :: std_isccp_tskin_gswp2_v1
    logical, intent(out)                    :: found_obs
    
    ! ---------------
    
    ! locals
    
    integer, parameter :: N_gswp2_compressed = 15238
    
    ! parameters for initial quality control and no-data-value treatment
    
    real,    parameter :: tskin_min = 200.
    real,    parameter :: tskin_max = 400.

    integer, parameter :: N_tiles = 41

    ! the following mapping is from 
    ! /land/l_data/CEOP/EOP3n4/coord/map_CEOP3n4_to_ISCCP_GSWP2.txt
    ! produced with 
    ! land01:/home/reichle/GMAO/station_data/CEOP/EOP3n4/matlab/map_GEOS5_to_ISCCP_GSWP2.m

    ! ISCCP_Tskin_GSWP2_grid_V1 files are available every 3h
    
    character(2)   :: HH
    character(4)   :: YYYY, MMDD
    character(300) :: fname
    
    integer :: i, istat
    
    real, dimension(N_gswp2_compressed)    :: tsclr
    
    real    :: tmp_obs
    
    integer :: land_i_gswp2, land_j_gswp2

    character(len=*), parameter :: Iam = 'read_obs_isccp_tskin_ceop3n4'
    character(len=400) :: err_msg
    
    integer, dimension(2,N_tiles) :: GEOS5_to_ISCCP

    ! ------------------------------------------
         
    
    GEOS5_to_ISCCP = reshape(  &
         (/                    &   
         64402,     96,        & 
         68663,   1687,        &
         68677,   1686,        &
         68771,   1792,        &
         68773,   1630,        &
         68774,   1792,        &
         68775,   1842,        &
         68811,   1791,        &
         68813,   1790,        &
         68814,   1840,        &
         68816,   1686,        &
         68819,   1685,        &
         68836,   1740,        &
         68837,   1629,        &
         68841,   1739,        &
         68842,   1739,        &
         68844,   1684,        &
         68845,   1738,        &
         68849,   1628,        &
         69075,   2146,        &
         69256,   1839,        &
         69301,   1738,        &
         80530,   5920,        &
         80668,   6477,        &
         81200,   7547,        &
         91079,   11144,       &
         91761,   12506,       &
         91762,   12505,       &
         91822,   12569,       &
         92290,   11258,       &
         97082,   13894,       &
         97435,   13833,       &
         99867,   13526,       &
         100925,  11630,       &
         100952,  11522,       &
         101511,  12243,       &
         101689,  12024,       &
         101896,  11578,       &
         101899,  11524,       &
         101901,  11523,       &
         106846,  14836        &
         /),                   &
         shape(GEOS5_to_ISCCP) &
         )
             
    
    ! -------------------------------------------------------------------

    if (N_catf/=N_tiles) then
       err_msg = 'error 1 -- use only for CEOP3n4_by_tile_144x91 domain'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if
    
    !write (logunit,*) 'error 1 -- use only for CEOP3n4_by_tile_144x91 domain'
    !stop
    !end if
    
    ! initialize
    
    found_obs = .false.

    isccp_tskin_gswp2_v1     = this_obs_param%nodata
    std_isccp_tskin_gswp2_v1 = this_obs_param%nodata
    
    ! assemble file name
    
    write (YYYY,'(i4.4)') date_time%year
    write (MMDD,'(i4.4)') date_time%month*100 + date_time%day
    write (HH,  '(i2.2)') date_time%hour
    
    fname = trim(this_obs_param%path) // '/' // '/Y' // YYYY // &
         '/M' // MMDD(1:2) // '/' // trim(this_obs_param%name) &
         // YYYY // MMDD // '_' // HH // 'z.bin'
    
    open(10, file=fname, form='unformatted', convert='big_endian', &
         action='read', status='old', iostat=istat)
    
    if (istat==0) then
       
       ! set found_obs=true (even if only nodata values in file)
       
       found_obs = .true.
       
       ! read observations from ISCCP file
       
       do i=1,N_gswp2_compressed
          
          read (10) land_i_gswp2, land_j_gswp2, tsclr(i)
          
       end do
       
       ! extract obs for CEOP3n4_by_tile_FV_144x91 domain
       
       do i=1,N_tiles
          
          ! double-check tile ids
          
          if (GEOS5_to_ISCCP(1,i)/=tile_coord_f(i)%tile_id) then          
             
             !write (logunit,*) 'error 2 -- only for CEOP3n4_by_tile_144x91 domain'
             !stop

             err_msg = 'error 2 -- only for CEOP3n4_by_tile_144x91 domain'
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)

          else
             
             tmp_obs = tsclr(GEOS5_to_ISCCP(2,i))
             
             ! basic QC
             
             if ( (tmp_obs>tskin_min) .and. (tmp_obs<tskin_max) ) then     
                
                isccp_tskin_gswp2_v1(i) = tmp_obs
                
             else
                
                isccp_tskin_gswp2_v1(i) = this_obs_param%nodata
                
             end if
             
          end if
          
       end do
       
       close (10, status='keep')
       
       ! --------------------------------
       
       ! set observation error standard deviation
       
       do i=1,N_catf
          std_isccp_tskin_gswp2_v1(i) = this_obs_param%errstd
       end do
       
       
    end if
    
    if (logit) write (logunit,*) 'done with read_obs_isccp_tskin_ceop3n4', &
         ' at date_time = ', date_time, ', read from ', trim(fname)
    
    !write(997,'(41f9.2)') isccp_tskin_gswp2_v1(1:41)
    
  end subroutine read_obs_isccp_tskin_ceop3n4
  
  ! *****************************************************************
  ! *****************************************************************
  
  subroutine read_obs_isccp_ts_ceop3n4_hdASC(                      &
       date_time, N_catf, tile_coord_f,                            &
       this_obs_param,                                             &
       found_obs, isccp_tskin_halfdeg, std_isccp_tskin_halfdeg )
    
    ! *** ONLY for "CEOP3n4_by_tile_FV_144x91" domain ***
    !
    ! read obs from half-deg ASCII ("hdASC") files
    !
    ! Read observations of land skin temperature from ISCCP data
    ! produced by Sarith on half-deg grid and written into ASCII files
    ! for CEOP3n4 locations only
    ! Set flag "found_obs" to true if observations are available 
    !  for assimilation (even if only "nodata" values in file...).
    !
    ! inputs to this subroutine:
    !  date_time = current model date and time 
    !  N_catf    = number of catchments in domain
    !
    ! reichle, 1 Apr 2010
    !
    ! --------------------------------------------------------------------
        
    implicit none
    
    ! inputs:
    
    type(date_time_type), intent(in) :: date_time
    
    integer, intent(in) :: N_catf
    
    type(tile_coord_type), dimension(:), pointer :: tile_coord_f  ! input
    
    type(obs_param_type), intent(in) :: this_obs_param
    
    ! outputs:
    
    real,    intent(out), dimension(N_catf) :: isccp_tskin_halfdeg
    real,    intent(out), dimension(N_catf) :: std_isccp_tskin_halfdeg
    logical, intent(out)                    :: found_obs
    
    ! ---------------
    
    ! locals
    
    integer, parameter :: N_halfdeg = 38
    
    ! parameters for initial quality control and no-data-value treatment
    
    real,    parameter :: tskin_min = 200.
    real,    parameter :: tskin_max = 400.

    integer, parameter :: N_tiles = 41

    ! the following mapping is produced with 
    ! land01:/home/reichle/GMAO/station_data/CEOP/EOP3n4/matlab/map_GEOS5_to_ISCCP_halfdeg.m

    integer, dimension(2,N_tiles) :: GEOS5_to_ISCCP = reshape( (/ &
         64402,        -999,    &
         68663,          12,    &
         68677,          11,    &
         68771,          13,    &
         68773,          18,    &
         68774,          16,    &
         68775,          17,    &
         68811,          21,    &
         68813,          24,    &
         68814,          25,    &
         68816,          15,    &
         68819,          19,    &
         68836,          20,    &
         68837,          22,    &
         68841,          27,    &
         68842,          23,    &
         68844,          26,    &
         68845,          29,    &
         68849,          28,    &
         69075,          32,    &
         69256,          31,    &
         69301,          30,    &
         80530,          37,    &
         80668,          38,    &
         81200,        -999,    &
         91079,           8,    &
         91761,          34,    &
         91762,          35,    &
         91822,          36,    &
         92290,           4,    &
         97082,        -999,    &
         97435,        -999,    &
         99867,          33,    &
         100925,         14,    &
         100952,         10,    &
         101511,          2,    &
         101689,          3,    &
         101896,          6,    &
         101899,          5,    &
         101901,          9,    &
         106846,          1 /), (/2,N_tiles/))

    ! ISCCP files are available every 3h
    
    character(2)   :: HH
    character(4)   :: YYYY, MMDD
    character(300) :: fname
    
    integer :: i, istat
    
    real, dimension(N_halfdeg)    :: tsclr
    
    real    :: tmp_obs
    
    integer :: i_ind, j_ind

    character(len=*), parameter :: Iam = 'read_obs_isccp_ts_ceop3n4_hdASC'
    character(len=400) :: err_msg
    
    ! -------------------------------------------------------------------

    if (N_catf/=N_tiles) then
       err_msg = 'error 1 -- use only for CEOP3n4_by_tile_144x91 domain'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    !write (logunit,*) 'error 1 -- use only for CEOP3n4_by_tile_144x91 domain'
    !stop
    !end if
    
    ! initialize
    
    found_obs = .false.

    isccp_tskin_halfdeg     = this_obs_param%nodata
    std_isccp_tskin_halfdeg = this_obs_param%nodata
    
    ! assemble file name
    
    write (YYYY,'(i4.4)') date_time%year
    write (MMDD,'(i4.4)') date_time%month*100 + date_time%day
    write (HH,  '(i2.2)') date_time%hour
    
    fname = trim(this_obs_param%path) // '/' // '/Y' // YYYY // &
         '/M' // MMDD(1:2) // '/' // trim(this_obs_param%name) &
         // YYYY // MMDD // '_' // HH // 'z.dat'
    
    open(10, file=fname, form='formatted', action='read', status='old', iostat=istat)
    
    if (istat==0) then
       
       ! set found_obs=true (even if only nodata values in file)
       
       found_obs = .true.
       
       ! read observations from ISCCP file
       
       do i=1,N_halfdeg
          
          read (10,*) j_ind, i_ind, tsclr(i)
          
       end do
       
       ! extract obs for CEOP3n4_by_tile_FV_144x91 domain
       
       do i=1,N_tiles
          
          ! double-check tile ids
          
          if (GEOS5_to_ISCCP(1,i)/=tile_coord_f(i)%tile_id) then          
             
             !write (logunit,*) 'error 2 -- only for CEOP3n4_by_tile_144x91 domain'
             !stop

             err_msg = 'error 2 -- only for CEOP3n4_by_tile_144x91 domain'
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
             
          else

             if (GEOS5_to_ISCCP(2,i)>0) then
                
                tmp_obs = tsclr(GEOS5_to_ISCCP(2,i))
                
             else
                
                tmp_obs = this_obs_param%nodata
                
             end if
             
             ! basic QC
             
             if ( (tmp_obs>tskin_min) .and. (tmp_obs<tskin_max) ) then     
                
                isccp_tskin_halfdeg(i) = tmp_obs
                
             else
                
                isccp_tskin_halfdeg(i) = this_obs_param%nodata
                
             end if
             
          end if
          
       end do
       
       close (10, status='keep')
       
       ! --------------------------------
       
       ! set observation error standard deviation
       
       do i=1,N_catf
          std_isccp_tskin_halfdeg(i) = this_obs_param%errstd
       end do
       
    end if
    
    if (logit) write (logunit,*) 'done with read_obs_isccp_ts_ceop3n4_hdASC', &
         ' at date_time = ', date_time, ', read from ', trim(fname)
    
    !write(997,'(41f9.2)') isccp_tskin_halfdeg(1:41)
    
  end subroutine read_obs_isccp_ts_ceop3n4_hdASC
  
  ! *****************************************************************

  subroutine read_obs_SMOS( date_time, N_catf, this_obs_param,        &
       dtstep_assim, tile_coord_f, obs2tile_grid_f, tile_grid_g_ESMF, &
       N_tile_in_cell_ij, tile_num_in_cell_ij, write_obslog,          &
       found_obs, SMOS_data, std_SMOS_data, SMOS_lon, SMOS_lat )

    ! reader for preprocessed SMOS Tb and soil moisture (SM) files
    !
    ! - SMOS Tbh/v and SM files contain half-orbit data
    ! - file stamp is UTC to the nearest 30 minutes
    ! - data are already projected onto the SMAP M36 EASE[v2] grid.
    ! - Tb can be "regular" or "fitted" (see LDASsa_DEFAULT_inputs_ensupd.nml)
    !
    ! "this_obs_param%descr" is used to determine which kind of file is read.
    !
    ! "this_obs_param%descr" must contain:
    !
    ! reg_Tb: - 'SMOS_reg_TbX', with X=h or v
    !         - '_A' or '_D', for ascending/descending
    !
    ! fit_Tb: - 'SMOS_fit_TbX', with X=h or v
    !         - '_A' or '_D', for ascending/descending
    !
    ! SM:     - 'SMOS_SM'
    !         - '_A' or '_D', for ascending/descending
    !
    !
    ! GDL, 22Oct10
    ! GDL, 21Mar11 - updated
    ! GDL, 28mar11 - switched fields and angle loops
    !
    ! 26 May 2011, reichle - included into LDASsa
    !  2 Jun 2011, reichle - merged Tb and SM readers
    ! 23 Aug 2013, reichle - added output of SMOS_lon, SMOS_lat
    ! 14 Nov 2013, reichle - added capability to read "fitted" SMOS Tb
    ! 24 Dec 2013, reichle - added output of "obslog" files
    !
    ! --------------------------------------------------------------

    implicit none

    ! inputs:

    type(date_time_type), intent(in) :: date_time
    type(obs_param_type), intent(in) :: this_obs_param
    
    integer,              intent(in) :: dtstep_assim, N_catf

    type(grid_def_type),  intent(in) :: obs2tile_grid_f

    type(ESMF_Grid),     intent(in) :: tile_grid_g_ESMF   ! needed for obs-to-tile mapping in cube-sphere tile space        

    type(tile_coord_type), dimension(:), pointer :: tile_coord_f  ! input

    integer, dimension(obs2tile_grid_f%N_lon,obs2tile_grid_f%N_lat), intent(in) :: &
         N_tile_in_cell_ij
    
    integer, dimension(:,:,:), pointer :: tile_num_in_cell_ij   ! input

    logical,              intent(in) :: write_obslog

    ! outputs:

    logical, intent(out)                    :: found_obs

    real,    intent(out), dimension(N_catf) :: SMOS_data, std_SMOS_data
    real,    intent(out), dimension(N_catf) :: SMOS_lon, SMOS_lat

    ! --------------------------------------

    ! local variables
        
    real,      parameter :: SM_min       =   0.   ! min allowed SM
    real,      parameter :: SM_max       =   0.6  ! max allowed SM

    real,      parameter :: SM_DQX_min   =   0.   ! min allowed SM DQX
    real,      parameter :: SM_DQX_max   =   0.2  ! max allowed SM DQX

    real,      parameter :: SM_std_max   =   0.2  ! max SM std-dev  in one M36 grid cell

    integer,   parameter :: SM_cnt_min   =   2    ! min # of SM obs in one M36 grid cell

    real,      parameter :: Tb_min       = 100.0  ! min allowed Tb
    real,      parameter :: Tb_max       = 320.0  ! max allowed Tb
    
    real,      parameter :: reg_Tb_std_max = 7.0  ! max Tb std-dev  in one M36 grid cell
                                                  ! (across contributing 15 km DGG cells)

    integer,   parameter :: reg_Tb_cnt_min = 2    ! min # of Tb obs in one M36 grid cell
                                                  ! (across contributing 15 km DGG cells)

    real,      parameter :: fit_Tb_std_max = 5.0  ! max std-dev between reg. and fitted Tb
                                                  ! (across all angles, a.k.a. fit error)
    
    integer,   parameter :: fit_Tb_cnt_min = 20   ! min # of reg. Tb obs contributing to fit
                                                  ! (across all angles)

    integer,   parameter :: dtstep_file  = 1800   ! time step of pre-proc. SMOS files
    
    integer,   parameter :: unitnum_off  = 10
    
    ! temporarily shift lat/lon of obs for computation of nearest tile to
    ! avoid ambiguous assignment of M09 model tile within M36 obs grid cell
    ! (center of M36 grid cell is equidistant from at least two M09 model 
    !  tiles) -- reichle, 23 Aug 2013
    
    real,      parameter :: tmp_shift_lon = 0.01
    real,      parameter :: tmp_shift_lat = 0.005
    
    ! --------------------------------------------------------

    integer              :: i, j, k, n, istat, secs_in_day
    integer              :: ind_tile, ind_angle, ind_start, ind_end
    integer              :: N_files, N_files_max, N_obs, N_ang
    integer              :: Tb_cnt_min

    logical              :: file_exists, SM_files, reg_Tb_files, hpol, keep_data

    real                 :: tmpreal, Tb_std_max
    
    type(date_time_type) :: date_time_low, date_time_upp
    type(date_time_type) :: date_time_obs_beg
    
    character(  2)       :: MM, DD, HH, MI, orbit_tag
    character(  4)       :: YYYY
    character( 12)       :: tmpstr12
    character( 16)       :: YYYYMMDD_HHMMSSz
    character( 20)       :: ftag
    character( 80)       :: tmpstr80
    character(300)       :: tmpfname
    
    integer,        dimension(N_catf)           :: N_obs_in_tile

    character(300), dimension(:),   allocatable :: fnames

    integer,        dimension(:),   allocatable :: unitnum    
    integer,        dimension(:,:), allocatable :: start_time, end_time
    integer,        dimension(:),   allocatable :: Asc_flag, N_obs_tmp, N_ang_tmp

    real,           dimension(:),   allocatable :: tmp_lon, tmp_lat, tmp_obs
    real,           dimension(:),   allocatable :: tmp_ang, tmp_std, tmp_DQX
    
    integer,        dimension(:),   allocatable :: tmp_cnt, tmp_tile_num
    integer,        dimension(:),   allocatable :: tmp_file_ind
    
    character(len=*), parameter :: Iam = 'read_obs_SMOS'
    character(len=400) :: err_msg

    ! -------------------------------------------------------------------
    
    ! initialize
    
    found_obs = .false.

    ! determine operating time range of sensor

    date_time_obs_beg = date_time_type(2010, 5,24, 0, 0, 0,-9999,-9999)

    ! return if date_time falls outside operating time range

    if (datetime_lt_refdatetime(date_time, date_time_obs_beg))  return
    
    ! ------------------------------


    ! read soil moisture or brightness temperature files? 

    if     (index(this_obs_param%descr,'_SM') /= 0) then

       SM_files = .true.                                     ! read SMOS SM files

    elseif (index(this_obs_param%descr,'_Tb') /= 0) then

       SM_files = .false.                                    ! read SMOS Tb files

    else

       err_msg = 'cannot interpret %descr'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)

    end if
    
    ! read ascending or descending files? 
    
    if     (index(this_obs_param%descr,'_A') /=0 ) then
       
       orbit_tag = '_A'
       
       if (this_obs_param%orbit/=1) then
          err_msg = 'inconsistent %descr and %orbit'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       end if

    elseif (index(this_obs_param%descr,'_D') /=0 ) then
       
       orbit_tag = '_D'
       
       if (this_obs_param%orbit/=2) then
          err_msg = 'inconsistent %descr and %orbit'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       end if
       
    else
       
       err_msg = 'unknown %descr or %orbit'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       
    end if

    ! read "regular" or "fitted" Tb files?
    
    if (.not. SM_files) then
       
       if     (index(this_obs_param%descr,'_reg') /= 0) then

          reg_Tb_files = .true.                              ! read regular SMOS Tb files
          
          Tb_std_max   = reg_Tb_std_max
          Tb_cnt_min   = reg_Tb_cnt_min
          
       elseif (index(this_obs_param%descr,'_fit') /= 0) then

          reg_Tb_files = .false.                             ! read fitted SMOS Tb files

          Tb_std_max   = fit_Tb_std_max
          Tb_cnt_min   = fit_Tb_cnt_min          

       else
          
          err_msg = 'cannot interpret %descr'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          
       end if

    end if
    
    ! ---------------------------
    !
    ! Define search interval for obs
    !
    !   [ date_time - dtstep_assim/2 + one_second, date_time + dtstep_assim/2 ]
    
    ! lower boundary
    
    date_time_low = date_time
    
    call augment_date_time( -dtstep_assim/2+1, date_time_low )

    ! find date_time that is exactly on next half-hour ("dtstep_file")
    
    secs_in_day = date_time_low%hour*3600+date_time_low%min*60+date_time_low%sec
    
    call augment_date_time( -secs_in_day, date_time_low )   ! go to previous 0z
    
    secs_in_day = (secs_in_day/dtstep_file + 1)*dtstep_file 
    
    call augment_date_time(  secs_in_day, date_time_low )   ! go to "next" half-hour
    
    ! upper boundary
    
    date_time_upp = date_time

    call augment_date_time(  dtstep_assim/2,   date_time_upp )

    ! -----------------------------------------------------------------
    !
    ! identify files that exist
    
    N_files_max = (dtstep_assim/dtstep_file) + 1 
    
    allocate(fnames(N_files_max))
    
    k = 0
    
    do while (datetime_le_refdatetime(date_time_low,date_time_upp))
       
       ! assemble file name
       
       if (SM_files) then
          
          ftag = 'SMOS_SM'
          
       else
          
          if (reg_Tb_files) then
             
             ftag = 'SMOS_reg_Tb'
             
          else
             
             ftag = 'SMOS_fit_Tb'
             
          end if
          
       end if
       
       write (YYYY,'(i4.4)') date_time_low%year
       write (MM,  '(i2.2)') date_time_low%month
       write (DD,  '(i2.2)') date_time_low%day 
       write (HH,  '(i2.2)') date_time_low%hour 
       write (MI,  '(i2.2)') date_time_low%min
       
       tmpfname = trim(this_obs_param%path) // '/' // YYYY // MM // '/' // &
            trim(ftag) // '_' // YYYY // MM // DD // '_' // HH // MI // orbit_tag //'.bin' 
       
       inquire(file=tmpfname, exist=file_exists)
       
       if (file_exists) then

          k = k+1
          
          if (k>N_files_max) then
             err_msg = 'too many files found'
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          end if
          
          fnames(k) = tmpfname
          
       end if
       
       call augment_date_time( dtstep_file, date_time_low )
       
    end do        ! end do while time step loop
    
    N_files = k

    ! ---------------------------------------------------------------
    !
    ! read data if files were found

    if (N_files>0) then

       allocate(unitnum(    N_files   ))

       allocate(start_time( N_files, 5))
       allocate(end_time(   N_files, 5))
       
       allocate(Asc_flag(   N_files   ))
       allocate(N_obs_tmp(  N_files   ))
       allocate(N_ang_tmp(  N_files   ))
       
       ! open files, read and interpret headers
       
       do k=1,N_files
          
          unitnum(k) = unitnum_off + k
          
          open(unitnum(k), file=trim(fnames(k)),form='unformatted', convert='big_endian',status='old', &
               access='SEQUENTIAL', iostat=istat)
          
          if (istat/=0) then
             
             err_msg = 'could not open file'
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
             
          else
             
             if (logit) write (logunit,'(400A)') 'reading file ' // trim(fnames(k))
             
          end if
          
          read(unitnum(k)) Asc_flag(  k  )  ! could also read version no.
          read(unitnum(k)) start_time(k,:)
          read(unitnum(k)) end_time(  k,:)
          read(unitnum(k)) N_obs_tmp( k  ),   N_ang_tmp(k)
          
          if (logit) write (logunit,*) '  Asc_flag   = ', Asc_flag(   k  )
          if (logit) write (logunit,*) '  start_time = ', start_time( k,:)
          if (logit) write (logunit,*) '  end_time   = ', end_time(   k,:)
          if (logit) write (logunit,*) '  N_obs_tmp  = ', N_obs_tmp(  k  )
          if (logit) write (logunit,*) '  N_ang_tmp  = ', N_ang_tmp(  k  )
          
       end do
       
       ! make sure N_ang is same in all files
       
       N_ang = N_ang_tmp(1)
       
       do k=2,N_files
          
          if ( N_obs_tmp(k)>0 .and. (N_ang/=N_ang_tmp(k)) ) then
             err_msg = 'angles differ between files'
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          end if
          
       end do
       
       ! allocate data variables
       
       N_obs = sum(N_obs_tmp(1:N_files))
       
       if (N_obs>0) then
          
          allocate(tmp_ang(N_ang))
          
          allocate(tmp_lon(N_obs))
          allocate(tmp_lat(N_obs))
          
          allocate(tmp_obs(N_obs))

          allocate(tmp_std(N_obs))
          allocate(tmp_cnt(N_obs))

          allocate(tmp_file_ind(N_obs))
          
          if (SM_files)  allocate(tmp_DQX(N_obs))
          
          ! loop through files and read data
          
          ind_end   = 0
          
          do k=1,N_files
             
             if (N_obs_tmp(k)>0) then
                
                ind_start = ind_end + 1
                
                ind_end   = ind_start + N_obs_tmp(k) - 1
                
                ! record to which file each obs belongs
                
                tmp_file_ind(ind_start:ind_end) = k

                ! continue with reading file (scalars in header were read above)
                
                read(unitnum(k)) tmp_ang           ! assume same angles in all files
                read(unitnum(k)) tmp_lon(ind_start:ind_end)
                read(unitnum(k)) tmp_lat(ind_start:ind_end)   
                
             
                if (SM_files) then
                   
                   ! read SMOS SM file
                   
                   read(unitnum(k)) tmp_obs(ind_start:ind_end)      !  1 SM
                   read(unitnum(k))                                 !  2 ST
                   read(unitnum(k))                                 !  3 tau
                   read(unitnum(k))                                 !  4 Tbh
                   read(unitnum(k))                                 !  5 Tbv
                   read(unitnum(k)) tmp_DQX(ind_start:ind_end)      !  6 SM RSTD
                   read(unitnum(k))                                 !  7 ST RSTD
                   read(unitnum(k))                                 !  8 tau RSTD
                   read(unitnum(k)) tmp_std(ind_start:ind_end)      !  9 std-dev SM
                   read(unitnum(k)) tmp_cnt(ind_start:ind_end)      ! 10 count SM
                   
                else
                   
                   ! read SMOS Tb file
                   
                   ! first time obs are read: figure out angle and polarization of interest
                   
                   if (ind_start==1) then
                      
                      ! find the index for the angle of interest
                      ! NOTE: after processing of namelist inputs, each species 
                      !       has a unique angle (see subroutine read_ens_upd_inputs())
                      
                      ind_angle = -9999
                      
                      do i=1,N_ang
                         
                         if (abs(tmp_ang(i)-this_obs_param%ang(1))<0.01)  ind_angle = i
                         
                      end do
                      
                      if (ind_angle<0) then
                         err_msg = 'Problem with incidence angle'
                         call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
                      end if
                      
                      ! need h-pol or v-pol?
                      
                      if     (this_obs_param%pol==1) then
                         
                         hpol = .true.
                         
                      elseif (this_obs_param%pol==2) then
                         
                         hpol = .false.
                         
                      else
                         
                         err_msg = 'Problem with polarization'
                         call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
                         
                      end if
                      
                   end if
                   
                   ! for each field, loop over all angles, keep data at angle of interest
                   
                   do i=1,N_ang           ! (1) Tbh
                      
                      if ( (i==ind_angle) .and. (      hpol) ) then
                         read(unitnum(k)) tmp_obs(ind_start:ind_end)
                      else
                         read(unitnum(k))
                      end if
                      
                   end do
                   
                   do i=1,N_ang           ! (2) Tbv
                      
                      if ( (i==ind_angle) .and. (.not. hpol) ) then
                         read(unitnum(k)) tmp_obs(ind_start:ind_end)
                      else
                         read(unitnum(k))
                      end if
                      
                   end do
                   
                   do i=1,N_ang           ! (3) std-dev Tbh
                      
                      if ( (i==ind_angle) .and. (      hpol) ) then
                         read(unitnum(k)) tmp_std(ind_start:ind_end)
                      else
                         read(unitnum(k))
                      end if
                      
                   end do
                   
                   do i=1,N_ang           ! (4) std-dev Tbv
                      
                      if ( (i==ind_angle) .and. (.not. hpol) ) then
                         read(unitnum(k)) tmp_std(ind_start:ind_end)
                      else
                         read(unitnum(k))
                      end if
                      
                   end do
                   
                   do i=1,N_ang           ! (5) count Tbh
                      
                      if ( (i==ind_angle) .and. (      hpol) ) then
                         read(unitnum(k)) tmp_cnt(ind_start:ind_end)
                      else
                         read(unitnum(k))
                      end if
                      
                   end do
                   
                   do i=1,N_ang           ! (6) count Tbv
                      
                      if ( (i==ind_angle) .and. (.not. hpol) ) then
                         read(unitnum(k)) tmp_cnt(ind_start:ind_end)
                      else
                         read(unitnum(k))
                      end if
                      
                   end do
                   
                   ! additional fields in file that are not currently read:
                   !
                   ! (7-8) RA Tbh-Tbv
                   ! (9-16) repeat the above for T3 and T4
                   
                end if  ! if SM_files

             end if     ! if N_obs_tmp(k)>0
             
          end do        ! loop through files
          
          ! -------------------------------------------------
          !
          ! eliminate no-data-values and data that fail initial QC
          ! and keep track how many obs survived from each file

          N_obs_tmp = 0  ! re-use N_obs_tmp 
          
          j=0
          
          do n=1,N_obs
             
             if (SM_files) then
                
                keep_data =                                 &
                     (tmp_obs( n) >  SM_min)     .and.      &  ! incl: any neg is nodata
                     (tmp_obs( n) <  SM_max)     .and.      &
                     (tmp_DQX( n) >  SM_DQX_min) .and.      &
                     (tmp_DQX( n) <  SM_DQX_max) .and.      &
                     (tmp_std( n) <  SM_std_max) .and.      &
                     (tmp_cnt( n) >= SM_cnt_min)         
                
             else
                
                keep_data =                                 &
                     (tmp_obs( n) >  Tb_min)     .and.      &  ! incl: any neg is nodata
                     (tmp_obs( n) <  Tb_max)     .and.      &
                     (tmp_std( n) <  Tb_std_max) .and.      &
                     (tmp_cnt( n) >= Tb_cnt_min)         
                
             end if
             
             if (keep_data) then
                
                j=j+1
                
                tmp_obs(j) = tmp_obs(n)
                tmp_lon(j) = tmp_lon(n)
                tmp_lat(j) = tmp_lat(n)

                N_obs_tmp(tmp_file_ind(n)) = N_obs_tmp(tmp_file_ind(n)) + 1
                
             end if
             
          end do
          
          N_obs = j  ! Note: This is NOT the final number of valid obs in "SMOS_data"!
          
          if (SM_files)  deallocate(tmp_DQX)
          
          deallocate(tmp_std)
          deallocate(tmp_cnt)
          
          deallocate(tmp_file_ind)          
          
          ! -------------------------------------------------
          !
          ! map obs to tiles
          !
          ! for each observation
          !     a) determine grid cell that contains lat/lon
          !     b) determine tile within grid cell that contains lat/lon
          
          if (N_obs>0) then
             
             allocate(tmp_tile_num(N_obs))

             ! shift M36 obs lat/lon for proper assignment if tile space M09/M03/M01 (tiles nest in M36)
             ! (as for the SMAP L1C obs readers)

             if ( index(obs2tile_grid_f%gridtype, 'EASEv2_M09')  /=0 .or.         &
                  index(obs2tile_grid_f%gridtype, 'EASEv2-M09')  /=0 .or.         &       ! allow outdated grid name only for M09
                  index(obs2tile_grid_f%gridtype, 'EASEv2_M03')  /=0 .or.         &
                  index(obs2tile_grid_f%gridtype, 'EASEv2_M01')  /=0       ) then

                ! temporarily shift lat/lon of obs for computation of nearest tile to
                ! avoid ambiguous assignment of M09 model tile within M36 obs grid cell
                ! (center of M36 grid cell is equidistant from at least two M09 model
                !  tiles) -- reichle, 23 Aug 2013

                call get_tile_num_for_obs(N_catf, tile_coord_f,               &
                     obs2tile_grid_f, tile_grid_g_ESMF,                       &
                     N_tile_in_cell_ij, tile_num_in_cell_ij,                  &
                     N_obs, tmp_lat, tmp_lon,                                 &
                     this_obs_param,                                          &
                     tmp_tile_num, &
                     tmp_shift_lat, tmp_shift_lon )

             else

                ! no shift in other tile spaces (e.g., cube-sphere), where shifting the obs lat/lon
                ! can assign the obs to a tile other than the one at the obs location

                call get_tile_num_for_obs(N_catf, tile_coord_f,               &
                     obs2tile_grid_f, tile_grid_g_ESMF,                       &
                     N_tile_in_cell_ij, tile_num_in_cell_ij,                  &
                     N_obs, tmp_lat, tmp_lon,                                 &
                     this_obs_param,                                          &
                     tmp_tile_num )

             end if

             ! --------------------------------------------------------------------------
             !
             ! the following block is no longer necessary, commented out
             ! - reichle, 14 Oct 2026
             ! 
             !  ! make sure center-of-mass of tile that administers obs 
             !  !  is within EASEv2 M36 obs grid cell, discard obs otherwise
             !  !  (by setting tmp_tile_num to negative value)
             !  ! - reichle, 31 Jan 2014
             !  !
             !  ! It is not 100 percent clear why this piece code had been added
             !  !  at the time.
             !  ! Chances are that it had to do with land-water mask issues and the
             !  !  distortion of EASE grid cells at high latitudes, and/or Gabrielle's
             !  !  use of an M36 innovations integration to derive Tb scaling files
             !  !  for the M09 (SMAP) system.
             !  ! The problem with the piece of code is that it throws out far too many 
             !  !  obs (at all latitudes) if the tile space is coarse, e.g., that of the 
             !  !  1/2 deg Lat/Lon grids of MERRA or MERRA-2.
             !  ! The piece of code may no longer be needed because of improvements in
             !  !  the obs readers and in get_obs_pred(), but the impact of removing the
             !  !  code on the SMAP L4_SM system is not clear.  At this time, just prior
             !  !  to finalizing the L4_SM "validated release", keep the code for the 
             !  !  EASEv2 M09 and M36 tile spaces that are relevant for the L4_SM 
             !  !  system, but drop it for all other tile spaces.
             !  ! - reichle, 3 Feb 2016
             !  
             !  if   (                                                               &
             !       (index(obs2tile_grid_f%gridtype, 'EASEv2_M09')  /=0) .or.           &
             !       (index(obs2tile_grid_f%gridtype, 'EASEv2_M36')  /=0)       )  then
             !     
             !     do ii=1,N_obs
             !     
             !        if (tmp_tile_num(ii)>0) then
             !           
             !           call MAPL_ease_convert('EASEv2_M36',        &
             !                tile_coord_f(tmp_tile_num(ii))%com_lat,  &
             !                tile_coord_f(tmp_tile_num(ii))%com_lon,  &
             !                M36_col_ind_tile, M36_row_ind_tile  )
             !           
             !           call MAPL_ease_convert('EASEv2_M36',        &
             !                tmp_lat(ii),                           &
             !                tmp_lon(ii),                           &
             !                M36_col_ind_obs,  M36_row_ind_obs  )
             !           
             !           if ( (nint(M36_col_ind_tile)/=nint(M36_col_ind_obs))  .or.     &
             !                (nint(M36_row_ind_tile)/=nint(M36_row_ind_obs))        )  &
             !                tmp_tile_num(ii) = -9999
             !           
             !        end if
             !        
             !     end do
             !  
             !  end if
             !
             ! --------------------------------------------------------------------------
             
             ! compute super-obs for each tile from all obs w/in that tile
             !     (also eliminate observations that are not in domain)
             
             SMOS_data = 0.
             SMOS_lon  = 0.
             SMOS_lat  = 0.

             N_obs_in_tile  = 0
             
             do i=1,N_obs
                
                ind_tile = tmp_tile_num(i)   ! 1<=tmp_tile_num<=N_catf (unless nodata)
                
                if (ind_tile>0) then         ! this step eliminates obs outside domain
                   
                   SMOS_data(ind_tile) = SMOS_data(ind_tile) + tmp_obs(i)
                   SMOS_lon( ind_tile) = SMOS_lon( ind_tile) + tmp_lon(i)
                   SMOS_lat( ind_tile) = SMOS_lat( ind_tile) + tmp_lat(i)
                   
                   N_obs_in_tile(ind_tile) = N_obs_in_tile(ind_tile) + 1
                   
                end if
                
             end do
             
             ! normalize
             
             do i=1,N_catf
                
                if (N_obs_in_tile(i)>1) then
                   
                   tmpreal = real(N_obs_in_tile(i))

                   SMOS_data(i) = SMOS_data(i)/tmpreal
                   SMOS_lon( i) = SMOS_lon( i)/tmpreal
                   SMOS_lat( i) = SMOS_lat( i)/tmpreal
                   
                elseif (N_obs_in_tile(i)==0) then
                   
                   SMOS_data(i) = this_obs_param%nodata
                   SMOS_lon( i) = this_obs_param%nodata
                   SMOS_lat( i) = this_obs_param%nodata
                   
                end if
                
             end do
             
             ! clean up
             
             deallocate(tmp_tile_num)
             
             ! --------------------------------
             
             ! set observation error standard deviation
             
             do i=1,N_catf
                std_SMOS_data(i) = this_obs_param%errstd
             end do
             
             ! --------------------------------
             
             if (any(N_obs_in_tile>0)) then
             
                found_obs = .true.
                
             else 
                
                found_obs = .false.
                
             end if
             
          end if
          
          deallocate(tmp_ang)
       
          deallocate(tmp_lon)
          deallocate(tmp_lat)
          
          deallocate(tmp_obs)
          
       end if
       
       do k=1,N_files
          
          close(unitnum(k),status='keep')
          
       end do
       
       deallocate(unitnum)

       deallocate(start_time)
       deallocate(end_time)         
       deallocate(Asc_flag)  
       deallocate(N_ang_tmp) 
       
    end if    ! if N_files>0

    ! -------------------------------------------------
    !
    ! write "obslog" file
    
    if (write_obslog) then
       
       YYYYMMDD_HHMMSSz = date_time2string(date_time)
       
       tmpstr80 = 'read_obs_SMOS()'  ! name of this subroutine
       
       do k=1,N_files
          
          write (tmpstr12,'(i12)') N_obs_tmp(k)   ! convert integer to string
          
          call add_to_obslog( YYYYMMDD_HHMMSSz, this_obs_param%descr, tmpstr80, &
               tmpstr12, fnames(k) )
          
       end do
       
    end if

    ! clean up

    if (N_files>0) deallocate(N_obs_tmp) 
    
    deallocate(fnames)
    
    if (logit) write (logunit,*) 'read_obs_SMOS(): done.'
    
  end subroutine read_obs_SMOS


  ! *****************************************************************

  subroutine read_obs_MODIS_VIIRS_SCF(                             &
       date_time, dtstep_assim, N_catf, tile_coord_f,              &
       obs2tile_grid_f, tile_grid_g_ESMF,                          &
       N_tile_in_cell_ij, tile_num_in_cell_ij,                     &
       this_obs_param, write_obslog,                               &
       found_obs, MVSCF_obs, std_MVSCF_obs, MVSCF_lon, MVSCF_lat )
    
    ! read MODIS or VIIRS snow cover fraction observations on MODIS/VIIRS 0.05-degree climate modeling grid (CMG)
    !
    ! MODIS Terra         : MOD10C1
    ! MODIS Aqua          : MYD10C1
    ! VIIRS JPSS1/NOAA-20 : VJ110C1 (launched 2017)
    ! VIIRS JPSS2/NOAA-21 : VJ210C1 (launched 2022)
    ! VIIRS S-NPP         : VNP10C1 (launched 2011, decommissioned 2026)
    !
    ! For now, assume that MODIS/VIIRS SCF resolution is finer than Catchment tile space 
    ! and super-ob data to tile space, with lat/lon coords of obs matching
    ! lat/lon coords of tiles 
    !
    ! reichle, 18 Oct 2023
    !
    ! amfox, 5 Nov 2026 - obs on tiles at a window boundary are assimilated only once;
    !   original file names ("granule_id") are written to the obslog
    !
    ! reichle, amfox, 23 Nov 2026: unified MODIS and VIIRS SCF reader
    !
    ! ------------------------------------------------------------------------------

    implicit none

    ! inputs

    type(date_time_type),                    intent(in)   :: date_time
    
    integer,                                 intent(in)   :: dtstep_assim           ! [seconds]
    integer,                                 intent(in)   :: N_catf
    
    type(tile_coord_type), dimension(:),     pointer      :: tile_coord_f             ! input
    
    type(grid_def_type),                     intent(in)   :: obs2tile_grid_f

    type(ESMF_Grid),     intent(in) :: tile_grid_g_ESMF   ! needed for obs-to-tile mapping in cube-sphere tile space
    
    integer,               dimension(obs2tile_grid_f%N_lon,obs2tile_grid_f%N_lat), intent(in) :: N_tile_in_cell_ij
    
    integer,               dimension(:,:,:), pointer      :: tile_num_in_cell_ij    ! input

    type(obs_param_type),                    intent(in)   :: this_obs_param

    logical,                                 intent(in)   :: write_obslog
    
    ! output

    logical,                                  intent(out) :: found_obs

    real,                  dimension(N_catf), intent(out) :: MVSCF_obs, std_MVSCF_obs, MVSCF_lon, MVSCF_lat

    ! ------------------------------------------------------------------------
    
    ! locals

    integer, parameter    :: dtstep_assim_max = 21600  ! [seconds]  avoid assim window spanning >=180 deg lon

    real,    parameter    :: CMG_dlon         = 0.05   ! [degrees]  longitude spacing     of CMG grid
    real,    parameter    :: CMG_dlat         = 0.05   ! [degrees]  latitude  spacing     of CMG grid
 
    real,    parameter    :: CMG_ll_lon       = -180.  ! [degrees]  lower-left  longitude of CMG grid
    real,    parameter    :: CMG_ur_lat       =   90.  ! [degrees]  upper-right latitude  of CMG grid
    
    character(  7)        :: MVSCF_product_ID
    
    character(  4)        :: YYYY
    character(  3)        :: DDD                       ! day of year 
    
    character( 12)        :: tmpstr12
    character( 16)        :: YYYYMMDD_HHMMSSz
    character( 80)        :: tmpstr80
    
    character(400)        :: fname
    character(256)        :: granule_id

    character(400), dimension(2) :: fname_list
        
    real                  :: overpass_hour, tmp_delta, tmp_real, max_delta_lon
    
    integer               :: N_files, N_lon, N_lat, N_tmp, nn, kk, ind, tmp_ind 
    integer               :: N_CMG_obs, N_good_data, tmp_ind_start, tmp_ind_last

    type(date_time_type)  :: date_time_beg,       date_time_end
    type(date_time_type)  :: date_time_beg_MVSCF, date_time_end_MVSCF
    type(date_time_type)  :: date_time_obs_beg,   date_time_obs_end

    real                  :: lon_beg,             lon_end
    real                  :: lon_beg_MVSCF,       lon_end_MVSCF
    
    integer               :: delta_day_beg,       delta_day_end
    integer               :: delta_day_beg_MVSCF, delta_day_end_MVSCF

    real                  :: lat_min,             lat_max

    real,    dimension(2) :: lon_min_vec,         lon_max_vec

    integer, dimension(2) :: N_lon_vec, year_vec, dofyr_vec, start_ind, last_ind, N_good_data_list

    real,    dimension(:),     allocatable :: CMG_obs, CMG_lon, CMG_lat

    integer, dimension(:),     allocatable :: tmp_tile_num

    integer, dimension(N_catf)             :: N_obs_in_tile
    
    character(len=*),          parameter   :: Iam = 'read_obs_MODIS_VIIRS_SCF'
    character(len=400)                     :: err_msg

    ! ------------------------------------------------------------------------------------
    !
    ! initialize
    
    found_obs        = .false.
    
    ! determine operating time range of platform with MODIS/VIIRS sensor

    date_time_obs_end = date_time_type(9999, 1, 1, 1, 1, 1,-9999,-9999)       ! default: no end date
    
    if     (trim(this_obs_param%descr) == 'MOD10C1') then
       date_time_obs_beg = date_time_type(2000, 2,24, 1,31, 0,-9999,-9999)    ! Terra
    elseif (trim(this_obs_param%descr) == 'MYD10C1') then
       date_time_obs_beg = date_time_type(2002, 7, 4, 8, 0, 0,-9999,-9999)    ! Aqua
    elseif (trim(this_obs_param%descr) == 'VJ110C1') then
       date_time_obs_beg = date_time_type(2018, 1, 5, 0, 0, 0,-9999,-9999)    ! JPSS1
    elseif (trim(this_obs_param%descr) == 'VJ210C1') then
       date_time_obs_beg = date_time_type(2023, 2,10, 0, 0, 0,-9999,-9999)    ! JPSS2
    elseif (trim(this_obs_param%descr) == 'VNP10C1') then
       date_time_obs_beg = date_time_type(2012, 1,19, 0, 0, 0,-9999,-9999)    ! S-NPP
       date_time_obs_end = date_time_type(2026,11, 3, 0, 0, 0,-9999,-9999)   
    else
       err_msg = 'Unknown obs_param%descr: ' // trim(this_obs_param%descr)
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    ! return if date_time falls outside operating time range

    if (datetime_lt_refdatetime(date_time,         date_time_obs_beg))  return    ! date_time too early for obs
    if (datetime_lt_refdatetime(date_time_obs_end, date_time        ))  return    ! date_time too late  for obs
    
    ! ----------------------------------------------------------------------------------
    !
    ! restrict assimilation time step to max allowed 

    if (dtstep_assim > dtstep_assim_max) then                 
       
       err_msg = 'dtstep_assim exceeds max allowed'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       
    end if 

    ! identify MODIS/VIIRS product and overpass hour
    !   (for VIIRS, see https://vlab.noaa.gov/web/towr-s/satellite-operations-updates)
    
    MVSCF_product_ID = this_obs_param%name(1:7)
    
    select case (MVSCF_product_ID)
       
    case('MOD10C1'); overpass_hour = 10.5               ! [hours]    Terra: 10:30am local time
       
    case('MYD10C1'); overpass_hour = 13.5               ! [hours]    Aqua:   1:30pm local time
       
    case('VJ110C1'); overpass_hour = 13.5               ! [hours]    JPSS1:  1:30pm local time
       
    case('VJ210C1'); overpass_hour = 13.5               ! [hours]    JPSS2:  1:30pm local time

    case('VNP10C1'); overpass_hour = 13.5               ! [hours]    S-NPP:  1:30pm local time

    end select
    
    
    ! determine beginning and end of assimilation window
    
    date_time_beg = date_time
    date_time_end = date_time
    
    call augment_date_time( -dtstep_assim/2, date_time_beg )
    call augment_date_time(  dtstep_assim/2, date_time_end )
    
    
    ! determine longitude band associated with assimilation window and local overpass hour
    !
    ! observations will be returned only for tiles with lon_end < tile_coord_f%com_lon <= lon_beg
    
    call localtime2longitude( date_time_beg, overpass_hour, lon_beg, delta_day_beg )
    call localtime2longitude( date_time_end, overpass_hour, lon_end, delta_day_end )
    
    
    ! determine (rough) longitude band for which MODIS/VIIRS obs need to be read    
    !
    ! --> because tiles have a non-zero extent, need to read MODIS/VIIRS obs in CMG grid cells located 
    !     in a wider band (lon_min-delta:lon_max+delta),
    !     where delta should be somewhat larger than max( tile_coord_f%max_lon - tile_coord_f%min_lon )
    
    tmp_delta = 3.*maxval( tile_coord_f(1:N_catf)%max_lon - tile_coord_f(1:N_catf)%min_lon )   ! [degrees]
    
    tmp_delta = tmp_delta/360.*86400.                                                          ! [seconds]
    
    date_time_beg_MVSCF = date_time_beg
    date_time_end_MVSCF = date_time_end

    call augment_date_time( -nint(tmp_delta), date_time_beg_MVSCF )
    call augment_date_time(  nint(tmp_delta), date_time_end_MVSCF )
   
    call localtime2longitude( date_time_beg_MVSCF, overpass_hour, lon_beg_MVSCF, delta_day_beg_MVSCF )
    call localtime2longitude( date_time_end_MVSCF, overpass_hour, lon_end_MVSCF, delta_day_end_MVSCF )
    
    ! adjust date_time_*_MVSCF to reflect calendar date at lon_*_MVSCF
    
    call augment_date_time( delta_day_beg_MVSCF*86400, date_time_beg_MVSCF )
    call augment_date_time( delta_day_end_MVSCF*86400, date_time_end_MVSCF )
        
    ! put together arguments for call(s) to read_MODIS_SCF_hdf() or read_VIIRS_SCF_hdf()
    
    lon_min_vec = MAPL_UNDEF
    lon_max_vec = MAPL_UNDEF

    year_vec    = -9999
    dofyr_vec   = -9999

    N_lon_vec   = 0

    if (lon_end_MVSCF < lon_beg_MVSCF) then
       
       if ( date_time_end_MVSCF%dofyr == date_time_beg_MVSCF%dofyr ) then
          
          ! need only one daily MODIS/VIIRS file and longitude band 
          
          N_files = 1                             
          
          lon_min_vec(1) = lon_end_MVSCF 
          lon_max_vec(1) = lon_beg_MVSCF
          
          year_vec(   1) = date_time_beg_MVSCF%year
          dofyr_vec(  1) = date_time_beg_MVSCF%dofyr
          
       else
          
          ! this should never happen for dtstep_assim_max=21600 and overpass_hour=10:30am or 1:30pm
          
          write (logunit,*) 'overpass_hour       = ', overpass_hour
          write (logunit,*) 'date_time           = ', date_time
          write (logunit,*) 'date_time_beg       = ', date_time_beg
          write (logunit,*) 'date_time_end       = ', date_time_end
          write (logunit,*) 'date_time_beg_MVSCF = ', date_time_beg_MVSCF
          write (logunit,*) 'date_time_end_MVSCF = ', date_time_end_MVSCF
          write (logunit,*) 'lon_beg             = ', lon_beg
          write (logunit,*) 'lon_end             = ', lon_end
          write (logunit,*) 'lon_beg_MVSCF       = ', lon_beg_MVSCF
          write (logunit,*) 'lon_end_MVSCF       = ', lon_end_MVSCF
          
          err_msg = 'encountered unexpected condition for longitude band!!!'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          
       end if
          
    else
       
       ! longitude band wraps around dateline, two daily MODIS/VIIRS files are needed 
       !   (this could also occur if lon_*_MVSCF=180., which would result in an
       !    empty first longitude band, but because of tmp_delta>0, this should
       !    never happen)
       
       N_files = 2
       
       lon_min_vec(1) = lon_end_MVSCF 
       lon_max_vec(1) = 179.999         ! use 179.999 such that zero-based last_ind<=N_lon-1 (see below)
       
       year_vec(   1) = date_time_end_MVSCF%year
       dofyr_vec(  1) = date_time_end_MVSCF%dofyr
       
       lon_min_vec(2) = -180.                                
       lon_max_vec(2) = lon_beg_MVSCF
       
       year_vec(   2) = date_time_beg_MVSCF%year
       dofyr_vec(  2) = date_time_beg_MVSCF%dofyr
       
    end if
    
    ! verify that longitude bands do not exceed max expected expected width 
    !  (add 0.1 degree of wiggle room)
    
    max_delta_lon = real(dtstep_assim_max + 2*nint(tmp_delta))/86400.*360. + 0.1   ! [degree]
    
    do nn=1,N_files
       
       if ( lon_max_vec(nn) - lon_min_vec(nn) > max_delta_lon ) then
          
          err_msg = 'longitude band too wide'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          
       end if

    end do


    ! determine latitude band covered by domain (no need to read obs outside domain)

    lat_min = minval( tile_coord_f(1:N_catf)%min_lat )
    lat_max = maxval( tile_coord_f(1:N_catf)%max_lat )

    
    ! determine N_lat and N_lon[_vec] (# CMG grid cells in lat/lon bands )

    start_ind(1) = (CMG_ur_lat - lat_max )/CMG_dlat
    last_ind(1)  = (CMG_ur_lat - lat_min )/CMG_dlat
        
    N_lat        = last_ind(1) - start_ind(1) + 1
    
    start_ind(1:N_files) = (lon_min_vec(1:N_files) - CMG_ll_lon)/CMG_dlon
    last_ind( 1:N_files) = (lon_max_vec(1:N_files) - CMG_ll_lon)/CMG_dlon
    
    N_lon_vec(1:N_files) = last_ind(1:N_files) - start_ind(1:N_files) + 1  
    
    N_lon        = sum( N_lon_vec(1:N_files) )
    
    ! allocate arrays for MODIS/VIIRS CMG data (max size that could possibly be needed for obs from both files)
    
    N_tmp = N_lon*N_lat

    allocate( CMG_obs(N_tmp) )
    allocate( CMG_lon(N_tmp) )
    allocate( CMG_lat(N_tmp) )
    
    
    ! read MODIS/VIIRS SCF obs from hdf/h5 files
    
    N_CMG_obs = 0       ! initialize counter for "good" obs returned by calls to read_MODIS_SCF_hdf(), read_VIIRS_SCF_hdf()
    
    do nn=1,N_files     ! loop through longitude bands (i.e., files)
       
       ! determine MODIS/VIIRS file name(s)
       
       write (YYYY,'(i4.4)') year_vec( nn)
       write (DDD, '(i3.3)') dofyr_vec(nn)
       
       ! determine sub-array of CMG_* 
       
       tmp_ind_start = N_CMG_obs + 1
       tmp_ind_last  = N_CMG_obs + N_lon_vec(nn)*N_lat
       
       select case (MVSCF_product_ID)
          
       case( 'MOD10C1', 'MYD10C1' )

          ! (renamed) files currently located at /discover/nobackup/projects/S2SHMA/MODIS/MOD10C1_V61/ (2010-2022)
          !
          ! in ensupd nml file, specify the file "name" according to the following template:
          ! 
          !     %name = 'MOD10C1.Ayyyyddd.061.hdf'
          !
          !                       1         2
          !              123456789012345678901234
          ! 
          !     MOD10C1 = MODIS product name
          !     .A      = "acquisition time" indicator
          !     yyyyddd = placeholder for year/day-of-year 
          !     .061    = version (Collection) indicator
          !     .hdf    = file name extension 
          ! 
          ! assuming the MODIS file naming convention remains unchanged, the version can then
          !  be specified in the nml file.

          fname =                                                                          &                                           
               trim(this_obs_param%path) // '/' // YYYY // '/' //                          &
               this_obs_param%name(1:9) // YYYY // DDD // this_obs_param%name(17:24)
          
          call read_MODIS_SCF_hdf( fname,                                                  &
               lon_min_vec(nn), lon_max_vec(nn), lat_min, lat_max,                         &
               N_good_data,                                                                &
               CMG_lon(tmp_ind_start:tmp_ind_last),                                        &
               CMG_lat(tmp_ind_start:tmp_ind_last),                                        &
               CMG_obs(tmp_ind_start:tmp_ind_last),                                        &
               granule_id                                               )
          
       case( 'VJ110C1', 'VJ210C1', 'VNP10C1')
          
          ! files must be renamed (production time stamp removed):
          !   original name: VJ110C1.AYYYYDDD.002.yyyydddhhmmss.h5
          !   renamed:       VJ110C1.AYYYYDDD.002.h5
          !
          ! in ensupd nml file, specify the file "name" according to the following template:
          !
          !     %name = 'VJ110C1.Ayyyyddd.002.h5'
          !     
          !                       1         2
          !              12345678901234567890123
          !     
          !     VJ110C1 = VIIRS product name (VNP10C1, VJ110C1, or VJ210C1)
          !     .A      = "acquisition time" indicator
          !     yyyyddd = placeholder for year/day-of-year 
          !     .002    = version (Collection) indicator
          !     .h5     = file name extension 
          !  
          ! Assuming the VIIRS file naming convention remains unchanged, the version can then
          !  be specified in the nml file.
          
          fname =                                                                          &                                           
               trim(this_obs_param%path) // '/' // YYYY // '/' //                          &
               this_obs_param%name(1:9) // YYYY // DDD // this_obs_param%name(17:23)

          call read_VIIRS_SCF_hdf( fname,                                                  &
               lon_min_vec(nn), lon_max_vec(nn), lat_min, lat_max,                         &
               N_good_data,                                                                &
               CMG_lon(tmp_ind_start:tmp_ind_last),                                        &
               CMG_lat(tmp_ind_start:tmp_ind_last),                                        &
               CMG_obs(tmp_ind_start:tmp_ind_last),                                        &
               granule_id                                               )
          
       end select
    
       N_CMG_obs = N_CMG_obs + N_good_data

       ! record number of good obs and file name for obslog
       
       N_good_data_list(nn) = N_good_data
       
       if (len_trim(granule_id)>0) then
          
          tmp_ind = index(trim(fname), '/', back=.true.)             ! position of last "/"
          
          if (tmp_ind>0) then
             fname_list(nn) = fname(1:tmp_ind) // trim(granule_id)   ! replace file name with granule id
          else
             fname_list(nn) = trim(granule_id)                       ! fname was only file name (no path)
          end if

       else
          
          fname_list(   nn) = fname                                  ! use fname b/c granule_id is empty
          
       end if
       
    end do
    
    ! write "obslog" file
    
    if (write_obslog) then
       
       YYYYMMDD_HHMMSSz = date_time2string(date_time)
       
       tmpstr80 = trim(Iam) // '()'                                  ! name of this subroutine
       
       do nn=1,N_files
          
          write (tmpstr12,'(i12)') N_good_data_list(nn)              ! convert integer to string
          
          call add_to_obslog( YYYYMMDD_HHMMSSz, this_obs_param%descr, tmpstr80, &
               tmpstr12, fname_list(nn) )
          
       end do
       
    end if
    
    ! return if no MODIS/VIIRS obs were found (found_obs=.false. per initialization above)    

    if (N_CMG_obs==0)  return


    ! map to tile space 
    
    allocate(tmp_tile_num(N_CMG_obs))
    
    call get_tile_num_for_obs( N_catf, tile_coord_f,               &
         obs2tile_grid_f, tile_grid_g_ESMF,                        &
         N_tile_in_cell_ij, tile_num_in_cell_ij,                   &
         N_CMG_obs, CMG_lat(1:N_CMG_obs), CMG_lon(1:N_CMG_obs),    &
         this_obs_param,                                           &
         tmp_tile_num )
    
    
    std_MVSCF_obs = this_obs_param%errstd
    
    MVSCF_obs     = 0.
    MVSCF_lon     = 0.
    MVSCF_lat     = 0.

    N_obs_in_tile = 0
    
    do kk=1,N_CMG_obs
       
       ind = tmp_tile_num(kk)          ! 1<=tmp_tile_num<=N_catf (unless nodata)
       
       if (ind>0) then                 ! this condition eliminates obs outside domain
          
          MVSCF_obs(    ind) = MVSCF_obs(    ind) + CMG_obs(kk)
          MVSCF_lon(    ind) = MVSCF_lon(    ind) + CMG_lon(kk)
          MVSCF_lat(    ind) = MVSCF_lat(    ind) + CMG_lat(kk)

          N_obs_in_tile(ind) = N_obs_in_tile(ind) + 1
          
       end if
       
    end do
    
    ! normalize
    
    do kk=1,N_catf
       if (N_obs_in_tile(kk)>0) then
          
          tmp_real      = real(N_obs_in_tile(kk))

          MVSCF_obs(kk) = MVSCF_obs(kk)/tmp_real
          MVSCF_lon(kk) = MVSCF_lon(kk)/tmp_real
          MVSCF_lat(kk) = MVSCF_lat(kk)/tmp_real
          
       else if (N_obs_in_tile(kk)==0) then
          
          MVSCF_obs(kk) = this_obs_param%nodata
          MVSCF_lon(kk) = this_obs_param%nodata
          MVSCF_lat(kk) = this_obs_param%nodata
          
       end if
    end do
    
    if (any(N_obs_in_tile>0)) then
       
       found_obs = .true.
       
    else 
       
       found_obs = .false.
       
    end if
    
    deallocate(tmp_tile_num)
  
    deallocate(CMG_obs)    
    deallocate(CMG_lon)
    deallocate(CMG_lat)

    ! to avoid double-counting of MODIS/VIIRS CMG obs, remove obs for tiles with center-of-mass longitude 
    !   falling outside the longitude band associated with assimilation window
    !
    ! the band excludes lon_end, so that a tile with com_lon exactly on the boundary between two
    !   assimilation windows gets its obs only once (e.g., EASEv2 M36 tiles at +-45 and +-135 deg
    !   for windows centered at 0z, 3z, ...)
    
    if (lon_end < lon_beg) then
       
       ! need only one longitude band (keep obs when lon_end<com_lon<=lon_beg)
       
       do kk=1,N_catf
          
          if ( (tile_coord_f(kk)%com_lon<=lon_end) .or. (tile_coord_f(kk)%com_lon>lon_beg) )  &
               MVSCF_obs(kk) = this_obs_param%nodata
          
       end do
       
    else
       
       ! longitude band wraps around dateline (keep obs when -180<=com_lon<=lon_beg or lon_end<com_lon<=180)
       
       do kk=1,N_catf
          
          if ( (tile_coord_f(kk)%com_lon>lon_beg) .and. (tile_coord_f(kk)%com_lon<=lon_end) )  &
               MVSCF_obs(kk) = this_obs_param%nodata
          
       end do
       
    end if
    

  end subroutine read_obs_MODIS_VIIRS_SCF

  ! *****************************************************************

  subroutine localtime2longitude( date_time, local_hour, longitude, delta_day )

    ! for date_time in UTC, find the longitude where the local time is local_hour;
    ! delta_day is the offset between the UTC calendar day and the calendar 
    !   day at the returned longitude
    ! when UTC and local time are exactly 12 hours offset, always return longitude=+180.
    !
    ! - reichle, 19 Oct 2023
    
    implicit none
        
    type(date_time_type), intent(in)  :: date_time     ! current date and time in UTC

    real,                 intent(in)  :: local_hour    ! fractional local hour (e.g., 1:30pm is 13.5); range=[0,24)

    real,                 intent(out) :: longitude     ! [degree]  -180 <  longitude <= 180 

    integer,              intent(out) :: delta_day     ! [days]      -1 <= delta_day <=   1
    
    ! ----------------------------------------------
    
    real                              :: UTC_hour, time_diff
    
    character(len=*),     parameter   :: Iam = 'localtime2longitude'
    character(len=400)                :: err_msg
    
    ! ---------------------------------------------------------------------------
    
    ! make sure local_hour is within range: 0 <= local_hour < 24
    
    if ( (local_hour < 0.) .or. (local_hour >= 24.) ) then
       
       err_msg = 'input local_hour falls outside allowed range of 0:24'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       
    end if
    
    ! initialize
    
    delta_day = 0
    
    ! determine fractional UTC hour and time difference with local_hour
    
    UTC_hour  = ( date_time%hour*3600 + date_time%min*60 + date_time%sec )/3600.  ! 0 <= UTC_hour < 24
    
    time_diff = local_hour - UTC_hour
    
    ! enforce -12. < time_diff <= 12. and determine associated date difference, if any
    
    if     (time_diff <= -12.) then
       
       delta_day  =  1

       time_diff  = time_diff + 24.   
       
    elseif (time_diff >   12.) then
       
       delta_day  = -1

       time_diff  = time_diff - 24.   
       
    end if
    
    ! determine longitude
    
    longitude = time_diff/24.*360. 
        
  end subroutine localtime2longitude
    
  ! *****************************************************************
  
  subroutine get_MODIS_granule_id( sd_id, granule_id )

    ! get original file name (incl. production time stamp) of MODIS hdf4 file from
    ! LOCALGRANULEID in global attribute "CoreMetadata.0" (ODL text), e.g.,
    !
    !    OBJECT                 = LOCALGRANULEID
    !      NUM_VAL              = 1
    !      VALUE                = "MYD10C1.A2020015.061.2020326041737.hdf"
    !    END_OBJECT             = LOCALGRANULEID
    !
    ! returns blank if not found
    !
    ! amfox, 3 Nov 2026
    !
    ! -------------------------------------------------------------------------------------------------

    implicit none

    integer,                        intent(in)  :: sd_id              ! from sfstart()

    character(*),                   intent(out) :: granule_id

    ! local variables

    integer                                     :: attr_index, data_type, attr_count, status, i1, i2, i3, i4

    character(256)                             :: attr_name

    character(:),                   allocatable :: core_metadata

    ! -------------------------------------------------

    granule_id = ''

    attr_index = sffattr( sd_id, 'CoreMetadata.0' )

    if (attr_index < 0) return

    status = sfgainfo( sd_id, attr_index, attr_name, data_type, attr_count )

    if (status < 0) return

    ! CoreMetadata.0 is a character attribute; return blank for any other type
    ! (sfrcatt() writes attr_count values of data_type, so the buffer below would be too small)

    if ((data_type /= DFNT_CHAR8 .and. data_type /= DFNT_UCHAR8) .or. attr_count <= 0) return

    allocate(character(attr_count) :: core_metadata)

    status = sfrcatt( sd_id, attr_index, core_metadata )

    if (status >= 0) then

       ! search only within the LOCALGRANULEID object, i.e., from "LOCALGRANULEID" to the next
       ! "END_OBJECT"; VALUE is the text between the first two double quotes there

       i2 = 0
       i3 = 0
       i4 = 0

       i1 = index( core_metadata, 'LOCALGRANULEID' )

       if (i1 > 0)  i4 = index( core_metadata(i1:),           'END_OBJECT' )   ! end of object (relative to i1)
       if (i4 > 0)  i2 = index( core_metadata(i1:i1+i4-2),    '"' )            ! opening quote (relative to i1)
       if (i2 > 0)  i3 = index( core_metadata(i1+i2:i1+i4-2), '"' )            ! closing quote (relative to i1+i2)

       if (i3 > 1)  granule_id = core_metadata(i1+i2:i1+i2+i3-2)

    end if

    deallocate(core_metadata)

  end subroutine get_MODIS_granule_id

  ! *****************************************************************

  subroutine read_MODIS_SCF_hdf( fname, lon_min, lon_max, lat_min, lat_max,   &
       N_good_data, CMG_lon, CMG_lat, CMG_SCF, granule_id )
    
    ! read snow cover area fraction (SCF) obs from daily MODIS Terra or Aqua M?D10C1, version 6.1 
    !   - Terra: https://nsidc.org/data/mod10c1/versions/61
    !   - Aqua:  https://nsidc.org/data/myd10c1/versions/61
    !   - daily data with spatial resolution of 0.05 deg on MODIS climate modeling grid (CMG)
    !   - Terra: missing days 2016 d. 50-58
    !   - data are read for the requested lat/lon range 
    !   - apply QC
    !
    ! reichle, 20 Oct 2023
    !
    ! Added output of "granule_id", which is the original MODIS file name including the production
    !  date/time stamp.  The MODIS file names on Discover were stripped of the production date/time
    !  stamp to make the file names predictable. The "granule_id" is returned so the information
    !  can be added into the "obslog" file by the calling subroutine read_obs_MODIS_VIIRS_SCF()
    ! - amfox, reichle, 4 Nov 2026
    !
    ! -------------------------------------------------------------------------------------------------
    
    implicit none
    
    character(*),          intent(in)  :: fname                             ! MODIS file name with full path 
    
    real,                  intent(in)  :: lon_min, lon_max                  ! -180 <= lon_* <= 180
    real,                  intent(in)  :: lat_min, lat_max                  !  -90 <= lat_* <=  90
    
    integer,               intent(out) :: N_good_data
    
    real,    dimension(:), intent(out) :: CMG_lon, CMG_lat, CMG_SCF         ! NOTE: 1-dim array on CMG grid

    character(256),        intent(out) :: granule_id                        ! original MODIS file name (incl. production time stamp)

    ! -------------------------------------------------

    ! local parameters
    
    ! ll/ur_lon/lat simply indicate the extent of the MODIS CMG grid
    !
    ! index increases from (-180,90) to (180,-90)  (southward and eastward)
    
    integer, parameter :: CMG_N_lon  = 7200
    integer, parameter :: CMG_N_lat  = 3600
    
    real,    parameter :: CMG_ll_lon = -180.    
    real,    parameter :: CMG_ll_lat =  -90.
    
    real,    parameter :: CMG_ur_lon =  180.
    real,    parameter :: CMG_ur_lat =   90.
    
    real,    parameter :: CMG_dlon   = 0.05
    real,    parameter :: CMG_dlat   = 0.05

    integer,                            parameter :: N_fields    = 3 

    character(22), dimension(N_fields), parameter :: field_names = (/       &
         'Day_CMG_Snow_Cover    ',                                          &   ! 1
         'Day_CMG_Clear_Index   ',                                          &   ! 2
         'Snow_Spatial_QA       '/)                                             ! 3

    !     1234567890123456789012
    !              1         2

    integer,         parameter :: SCF_nodata          = -9999. 
    
    integer(int16),  parameter :: qc_snow_cover_max   = 100    ! exclude lake ice, night, inland water, ocean, etc
    integer(int16),  parameter :: qc_clear_index_min  =  20    ! ensure sufficiently clear conditions
    integer(int16),  parameter :: qc_snow_spatial_max =   2    ! data quality (0=best, 1=good, 2=OK, 3=poor, 4=other)
    
    integer,         parameter :: DFACC_READ          =   1    ! from hdf.inc
    
    integer,         parameter :: uint8_min           =   0    
    integer,         parameter :: uint8_max           = 255


    ! local variables
    
    integer                                         :: N_lon, N_lat, N_tmp, ii, jj, kk, nn

    real,               dimension(:),   allocatable :: lon_c
    real,               dimension(:),   allocatable :: lat_c

    real,               dimension(:),   allocatable :: lon_ind
    real,               dimension(:),   allocatable :: lat_ind

    integer,            dimension(2)                :: start, edge, stride, last, dimsizes
    
    logical                                         :: file_exists, keep_data
    
    integer                                         :: status, sd_id, sds_id, sds_index
    
    character(64)                                   :: sds_name

    integer                                         :: rank, data_type, num_attrs

    integer(int16),     dimension(:,:), allocatable :: Snow_Cover
    integer(int16),     dimension(:,:), allocatable :: Clear_Index
    integer(int16),     dimension(:,:), allocatable :: Snow_Spatial_QA
    
    character(kind=c_char, len=1), dimension(:,:), allocatable :: tmp_char1

    character(len=*),                     parameter :: Iam = 'read_MODIS_SCF_hdf'
    character(len=400)                              :: err_msg
    
    ! -------------------------------------------------------------------------
    !
    ! make sure file exists
    
    granule_id = ''

    inquire( file=trim(fname), exist=file_exists )
    
    if (.not. file_exists ) then
       
       if (logit) then
          write (logunit,'(400A)') trim(Iam), ': cannot find file  ', trim(fname)
          write (logunit,*       ) 'not reading MODIS SCF obs'
       end if

       N_good_data = 0

       return
       
    end if
    
    ! ensure lon_* and lat_* inputs are within range
    
    if ( (lon_min < CMG_ll_lon) .or.           &
         (lon_max > CMG_ur_lon) .or.           & 
         (lat_min < CMG_ll_lat) .or.           &
         (lat_max > CMG_ur_lat)       ) then

       err_msg = 'lat/lon min/max inputs out of range'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
              
    end if
    
    ! determine MODIS CMG array indices for requested lat/lon_min/max range
    
    ! MODIS CMG hdf files: 
    !  - lon-by-lat (NOTE: The metadata "s.Vgroup(1).Vgroup(1).SDS(1).Dims.Size" returned
    !                      by Matlab's hdfinfo() confusingly suggests that CMG files are 
    !                      lat-by-lon, which is not the case!)
    !  - index values increase eastward and southward

    start(1)  = (lon_min    - CMG_ll_lon)/CMG_dlon      ! 0-based [as required for hdf read]
    start(2)  = (CMG_ur_lat - lat_max   )/CMG_dlat      ! 0-based [as required for hdf read]
    
    last(1)   = (lon_max    - CMG_ll_lon)/CMG_dlon      ! 0-based [as required for hdf read]
    last(2)   = (CMG_ur_lat - lat_min   )/CMG_dlat      ! 0-based [as required for hdf read]
    
    N_lon     = last(1) - start(1) + 1
    N_lat     = last(2) - start(2) + 1 
    
    edge(1)   = N_lon
    edge(2)   = N_lat
    
    stride(1) = 1
    stride(2) = 1
    


    ! ! dbg ! ! write (*,*)  '###############################################################################'
    ! ! dbg ! ! write (*,*)  Iam // '():'
    ! ! dbg ! ! write (*,*)  'size(CMG_SCF), N_lon, N_lat   = ', size(CMG_SCF), N_lon, N_lat
    ! ! dbg ! ! write (*,*)  'lon_min, lon_max              = ', lon_min, lon_max
    ! ! dbg ! ! write (*,*)  'lat_min, lat_max              = ', lat_min, lat_max       
    ! ! dbg ! ! write (*,*)  'start [lon, lat]              = ', start
    ! ! dbg ! ! write (*,*)  'last  [lon, lat]              = ', last
    ! ! dbg ! ! write (*,*)  'edge  [lon, lat]              = ', edge
    ! ! dbg ! ! write (*,*)  '###############################################################################'    
    


    ! checks array dimensions
    
    N_tmp = N_lon*N_lat
           
    if ( (N_tmp /= size(CMG_lon)) .or.            &
         (N_tmp /= size(CMG_lat)) .or.            &
         (N_tmp /= size(CMG_SCF))      ) then
       
       err_msg = 'inconsistent array dimensions'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       
    end if
    
    ! check array bounds
    
    if ( ( start(1) < 0       ) .or. ( start(1) > CMG_N_lon - 1 ) .or.         &
         ( start(2) < 0       ) .or. ( start(2) > CMG_N_lat - 1 ) .or.         &
         ( last( 1) < 0       ) .or. ( last( 1) > CMG_N_lon - 1 ) .or.         &
         ( last( 2) < 0       ) .or. ( last( 2) > CMG_N_lat - 1 ) .or.         &
         ( start(1) > last(1) ) .or. ( start(2) > last(2)       )              & 
         ) then  
       
       err_msg = 'start/edge indices out of bounds'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
              
    end if

    if (logit) then
       write (logunit,'(400A)') trim(Iam), '(): reading MODIS SCF obs from  ', trim(fname)
       write (logunit,*       ) '  N_lon, N_lat, lon_min, lon_max, lat_min, lat_max = '
       write (logunit,*       ) N_lon, N_lat, lon_min, lon_max, lat_min, lat_max       
    end if
    

    ! allocate arrays

    allocate(lon_c(  N_lon))
    allocate(lat_c(  N_lat))
    
    allocate(lon_ind(N_lon))
    allocate(lat_ind(N_lat))

    allocate(Snow_Cover     (N_lon,N_lat))
    allocate(Clear_Index    (N_lon,N_lat))
    allocate(Snow_Spatial_QA(N_lon,N_lat))

    allocate(tmp_char1(      N_lon,N_lat))

    ! --------------------------
    
    ! determine center lat/lon of CMG cells 

    lon_ind = (/(ii, ii=0, N_lon-1, 1)/)               ! =0:(N_lon-1)
    lat_ind = (/(jj, jj=0, N_lat-1, 1)/)               ! =0:(N_lat-1)

    ! lat_c, lon_c are lat/lon at center of CMG grid cell 
    
    lon_c     = CMG_ll_lon + 0.5*CMG_dlon + (start(1)+lon_ind)*CMG_dlon
    lat_c     = CMG_ur_lat - 0.5*CMG_dlat - (start(2)+lat_ind)*CMG_dlat
        
    ! --------------------------
    
    ! open hdf file (read-only) and initialize SD interface 
    
    sd_id = sfstart(trim(fname), DFACC_READ)

    if (sd_id<0) then
              
       err_msg = 'cannot sfstart (open) file: ' // trim(fname)
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       
    end if
    
    ! get original file name (incl. production time stamp) because files are renamed; returned to
    ! read_obs_MODIS_VIIRS_SCF() for the obslog, identifies the exact obs file version used in an experiment

    call get_MODIS_granule_id( sd_id, granule_id )

    ! read data

    do nn=1,N_fields
       
       sds_index = sfn2index( sd_id, trim(field_names(nn)) )
       sds_id    = sfselect(  sd_id, sds_index             )


       status    = sfginfo( sds_id, sds_name, rank, dimsizes, data_type, num_attrs )
       
       if ( (dimsizes(1)/=CMG_N_lon) .or. (dimsizes(2)/=CMG_N_lat) ) then 

          err_msg = 'dimensions in hdf file do not match CMG_N_lon and/or CMG_N_lat'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          
       end if
       

       ! #########################################################
       ! ! dbg ! ! write (*,*)  'sds_name                   = ', trim(sds_name)
       ! ! dbg ! ! write (*,*)  'rank, data_type, num_attrs = ', rank, data_type, num_attrs
       ! ! dbg ! ! write (*,*)  'dimsizes                   = ', dimsizes
       ! #########################################################

          
       select case (nn)
          
       case (1); status = sfrdata( sds_id, start, stride, edge, tmp_char1 ); Snow_Cover      = ichar(tmp_char1,2)
       case (2); status = sfrdata( sds_id, start, stride, edge, tmp_char1 ); Clear_Index     = ichar(tmp_char1,2)
       case (3); status = sfrdata( sds_id, start, stride, edge, tmp_char1 ); Snow_Spatial_QA = ichar(tmp_char1,2)
          
       case default; call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'unknown field')
             
       end select
       
       if (status/=0) then
          
          err_msg = 'error reading data from hdf file: ' // trim(fname)
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
   
       end if

       status   = sfendacc(sds_id)                   ! terminate access to SDS (field)
          
    end do
    
    status = sfend(sd_id)                            ! close hdf file and SD interface


    ! #################################################################################
    ! ! dbg ! ! write (*,*)  'Snow_Cover(1:10,1:5)='
    ! ! dbg ! ! write (*,*)  Snow_Cover(1:10,1:5)
    ! ! dbg ! ! write (*,*)  'Clear_Index(1:10,1:5)='
    ! ! dbg ! ! write (*,*)  Clear_Index(1:10,1:5)
    ! ! dbg ! ! write (*,*)  'Snow_Spatial_QA(1:10,1:5)='
    ! ! dbg ! ! write (*,*)  Snow_Spatial_QA(1:10,1:5)
    
    ! ! dbg ! ! !if ( (lon_min>-138) .and. (lon_min<-134) ) then
    ! ! dbg ! ! if (.false.) then
    ! ! dbg ! !    do jj=1,N_lat     
    ! ! dbg ! !       write(997) Snow_Cover(     jj,:)
    ! ! dbg ! !       write(998) Clear_Index(    jj,:)
    ! ! dbg ! !       write(999) Snow_Spatial_QA(jj,:)
    ! ! dbg ! !    end do
    ! ! dbg ! !    write (*,*) 'stopping after file dump '
    ! ! dbg ! !    stop
    ! ! dbg ! ! end if
    ! #################################################################################



    ! check range (make sure uint8 from hdf file is correctly translated into Fortran integer)

    if ( any(Snow_Cover      < uint8_min) .or.          &
         any(Snow_Cover      > uint8_max) .or.          &
         any(Clear_Index     < uint8_min) .or.          &
         any(Clear_Index     > uint8_max) .or.          &
         any(Snow_Spatial_QA < uint8_min) .or.          &
         any(Snow_Spatial_QA > uint8_max)       ) then
       
       err_msg = 'unexpected range in data from hdf file'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       
    end if
    
    ! -------------------------------------
    !
    ! apply QC and put SCF obs into output array
    
    CMG_lon = SCF_nodata                             ! initialize
    CMG_lat = SCF_nodata                             ! initialize
    CMG_SCF = SCF_nodata                             ! initialize

    kk      = 0                                      ! initialize counter for "good" data

    do ii=1,N_lon
       do jj=1,N_lat
          
          ! note: Snow_Cover >= 0 per range check above, no need to check for minimum 
          
          keep_data =                                                  &  
               (Snow_Cover(     ii,jj) <= qc_snow_cover_max  )  .and.  &  ! 0<=SCF<=100 (1) 
               (Clear_Index(    ii,jj) >  qc_clear_index_min )  .and.  &  ! sufficiently clear sky (2)
               (Snow_Spatial_QA(ii,jj) <= qc_snow_spatial_max)            ! keep "best", "good", or "OK" quality (3)
          
          ! (1)  excludes "lake ice", "night", "inland water", "ocean", "cloud obscured water", "data not mapped", "fill"
          ! (2)  clear_index>100 already removed via qc_snow_cover_max
          ! (3)  excludes Antarctica
          
          if (keep_data) then

             kk = kk + 1
             
             ! raw SCF value is for clear portion of grid cell only, need to normalize with Clear_Index
             
             CMG_SCF(kk) = real(Snow_Cover(ii,jj))/real(Clear_Index(ii,jj)) 
             
             CMG_lon(kk) = lon_c(ii)
             CMG_lat(kk) = lat_c(jj)
             
          end if
          
       end do
    end do
    
    N_good_data = kk
    
    if (logit)  write (logunit,*) 'N_good_data = ', N_good_data
        
    deallocate(lat_c)
    deallocate(lon_c)
    
    deallocate(lat_ind)
    deallocate(lon_ind)

    deallocate(Snow_Cover     )
    deallocate(Clear_Index    )
    deallocate(Snow_Spatial_QA)

  end subroutine read_MODIS_SCF_hdf
 
  ! *****************************************************************
  
  subroutine read_VIIRS_SCF_hdf( fname, lon_min, lon_max, lat_min, lat_max,   &
       N_good_data, CMG_lon, CMG_lat, CMG_SCF, granule_id )
    
    ! read snow cover area fraction (SCF) obs from daily VIIRS V[NP|J1|J2]10C1, version 2 (hdf5)
    !   - S-NPP:  https://nsidc.org/data/vnp10c1/versions/2
    !   - JPSS1:  https://nsidc.org/data/vj110c1/versions/2
    !   - JPSS2:  https://nsidc.org/data/vj210c1/versions/2
    !   - daily data with spatial resolution of 0.05 deg on MODIS/VIIRS climate modeling grid (CMG)
    !   - data are read for the requested lat/lon range 
    !   - apply QC
    !
    ! amfox, 2 Nov 2026 - hdf5 version for VIIRS, adapted from read_MODIS_SCF_hdf()
    !
    ! Added output of "granule_id", which is the original VIIRS file name including the production
    !  date/time stamp (global attribute "LocalGranuleID").  The VIIRS file names on Discover are
    !  stripped of the production date/time stamp to make the file names predictable. The
    !  "granule_id" is returned so the information can be added into the "obslog" file by the
    !  calling subroutine read_obs_MODIS_VIIRS_SCF()
    ! - amfox, 5 Nov 2026
    !
    ! -------------------------------------------------------------------------------------------------
    
    implicit none
    
    character(*),          intent(in)  :: fname                             ! VIIRS file name with full path
    
    real,                  intent(in)  :: lon_min, lon_max                  ! -180 <= lon_* <= 180
    real,                  intent(in)  :: lat_min, lat_max                  !  -90 <= lat_* <=  90
    
    integer,               intent(out) :: N_good_data
    
    real,    dimension(:), intent(out) :: CMG_lon, CMG_lat, CMG_SCF         ! NOTE: 1-dim array on CMG grid

    character(256),        intent(out) :: granule_id                        ! original VIIRS file name (incl. production time stamp)
    
    ! -------------------------------------------------

    ! local parameters
    
    ! ll/ur_lon/lat simply indicate the extent of the CMG grid
    !
    ! index increases from (-180,90) to (180,-90)  (southward and eastward)
    
    integer, parameter :: CMG_N_lon  = 7200
    integer, parameter :: CMG_N_lat  = 3600
    
    real,    parameter :: CMG_ll_lon = -180.    
    real,    parameter :: CMG_ll_lat =  -90.
    
    real,    parameter :: CMG_ur_lon =  180.
    real,    parameter :: CMG_ur_lat =   90.
    
    real,    parameter :: CMG_dlon   = 0.05
    real,    parameter :: CMG_dlat   = 0.05

    integer,                            parameter :: N_fields    = 3 

    character(*),                       parameter :: field_path  = '/HDFEOS/GRIDS/VIIRS_Daily_SnowCover_CMG/Data Fields/'

    character(11), dimension(N_fields), parameter :: field_names = (/       &
         'Snow_Cover ',                                                     &   ! 1
         'Clear_Index',                                                     &   ! 2
         'Basic_QA   '/)                                                        ! 3

    !     12345678901
    !              1

    integer,         parameter :: SCF_nodata          = -9999. 
    
    integer,         parameter :: qc_snow_cover_max   = 100    ! exclude no decision, night, lake, ocean, fill, etc
    integer,         parameter :: qc_clear_index_min  =  20    ! ensure sufficiently clear conditions
    integer,         parameter :: qc_clear_index_max  = 100    ! exclude flag values (e.g., Antarctica)
    integer,         parameter :: qc_basic_qa_good    =   0    ! keep Basic_QA=0 ("good" quality)
    integer,         parameter :: qc_basic_qa_other   =   3    ! keep Basic_QA=3 ("other", low illumination)
    
    integer,         parameter :: uint8_min           =   0    
    integer,         parameter :: uint8_max           = 255


    ! local variables
    
    integer                                         :: N_lon, N_lat, N_tmp, ii, jj, kk, nn

    real,               dimension(:),   allocatable :: lon_c
    real,               dimension(:),   allocatable :: lat_c

    real,               dimension(:),   allocatable :: lon_ind
    real,               dimension(:),   allocatable :: lat_ind

    integer,            dimension(2)                :: start, last

    integer,            dimension(7)                :: dimsizes
    
    logical                                         :: file_exists, keep_data
    
    integer                                         :: rank
    
    type(hdf5read)                                  :: h5r

    integer,            dimension(:,:), allocatable :: Snow_Cover
    integer,            dimension(:,:), allocatable :: Clear_Index
    integer,            dimension(:,:), allocatable :: Basic_QA

    character(len=*),                     parameter :: Iam = 'read_VIIRS_SCF_hdf'
    character(len=400)                              :: err_msg
    
    ! -------------------------------------------------------------------------
    !
    ! make sure file exists

    granule_id = ''
    
    inquire( file=trim(fname), exist=file_exists )
    
    if (.not. file_exists ) then
       
       if (logit) then
          write (logunit,'(400A)') trim(Iam), ': cannot find file  ', trim(fname)
          write (logunit,*       ) 'not reading VIIRS SCF obs'
       end if

       N_good_data = 0

       return
       
    end if
    
    ! ensure lon_* and lat_* inputs are within range
    
    if ( (lon_min < CMG_ll_lon) .or.           &
         (lon_max > CMG_ur_lon) .or.           & 
         (lat_min < CMG_ll_lat) .or.           &
         (lat_max > CMG_ur_lat)       ) then

       err_msg = 'lat/lon min/max inputs out of range'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
              
    end if
    
    ! determine CMG array indices for requested lat/lon_min/max range
    
    ! VIIRS CMG hdf5 files:
    !  - lat-by-lon in the file (3600x7200), which is lon-by-lat in Fortran
    !  - index values increase eastward and southward

    start(1)  = (lon_min    - CMG_ll_lon)/CMG_dlon      ! 0-based [as required for hdf read]
    start(2)  = (CMG_ur_lat - lat_max   )/CMG_dlat      ! 0-based [as required for hdf read]
    
    last(1)   = (lon_max    - CMG_ll_lon)/CMG_dlon      ! 0-based [as required for hdf read]
    last(2)   = (CMG_ur_lat - lat_min   )/CMG_dlat      ! 0-based [as required for hdf read]
    
    N_lon     = last(1) - start(1) + 1
    N_lat     = last(2) - start(2) + 1 

    ! checks array dimensions
    
    N_tmp = N_lon*N_lat
           
    if ( (N_tmp /= size(CMG_lon)) .or.            &
         (N_tmp /= size(CMG_lat)) .or.            &
         (N_tmp /= size(CMG_SCF))      ) then
       
       err_msg = 'inconsistent array dimensions'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       
    end if
    
    ! check array bounds
    
    if ( ( start(1) < 0       ) .or. ( start(1) > CMG_N_lon - 1 ) .or.         &
         ( start(2) < 0       ) .or. ( start(2) > CMG_N_lat - 1 ) .or.         &
         ( last( 1) < 0       ) .or. ( last( 1) > CMG_N_lon - 1 ) .or.         &
         ( last( 2) < 0       ) .or. ( last( 2) > CMG_N_lat - 1 ) .or.         &
         ( start(1) > last(1) ) .or. ( start(2) > last(2)       )              & 
         ) then  
       
       err_msg = 'start/edge indices out of bounds'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
              
    end if

    if (logit) then
       write (logunit,'(400A)') trim(Iam), '(): reading VIIRS SCF obs from  ', trim(fname)
       write (logunit,*       ) '  N_lon, N_lat, lon_min, lon_max, lat_min, lat_max = '
       write (logunit,*       ) N_lon, N_lat, lon_min, lon_max, lat_min, lat_max       
    end if
    

    ! allocate arrays

    allocate(lon_c(  N_lon))
    allocate(lat_c(  N_lat))
    
    allocate(lon_ind(N_lon))
    allocate(lat_ind(N_lat))

    allocate(Snow_Cover (N_lon,N_lat))
    allocate(Clear_Index(N_lon,N_lat))
    allocate(Basic_QA   (N_lon,N_lat))

    ! --------------------------
    
    ! determine center lat/lon of CMG cells 

    lon_ind = (/(ii, ii=0, N_lon-1, 1)/)               ! =0:(N_lon-1)
    lat_ind = (/(jj, jj=0, N_lat-1, 1)/)               ! =0:(N_lat-1)

    ! lat_c, lon_c are lat/lon at center of CMG grid cell 
    
    lon_c     = CMG_ll_lon + 0.5*CMG_dlon + (start(1)+lon_ind)*CMG_dlon
    lat_c     = CMG_ur_lat - 0.5*CMG_dlat - (start(2)+lat_ind)*CMG_dlat
        
    ! --------------------------
    
    ! open hdf5 file (read-only)
    
    call h5r%openFile(trim(fname))
    
    ! get original file name (incl. production time stamp) because files are renamed; returned to
    ! read_obs_MODIS_VIIRS_SCF() for the obslog, identifies the exact obs file version used in an experiment
    ! (blank if the attribute is missing or cannot be read)

    call h5r%readAttribute('LocalGranuleID', granule_id)

    ! read data

    do nn=1,N_fields
       
       call h5r%queryDataset(field_path // trim(field_names(nn)), rank, dimsizes)

       if ( (rank/=2) .or. (dimsizes(1)/=CMG_N_lon) .or. (dimsizes(2)/=CMG_N_lat) ) then

          err_msg = 'dimensions in hdf5 file do not match CMG_N_lon and/or CMG_N_lat'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          
       end if
       
       select case (nn)
          
       case (1); call h5r%readDataset(Snow_Cover,  start)
       case (2); call h5r%readDataset(Clear_Index, start)
       case (3); call h5r%readDataset(Basic_QA,    start)
          
       case default; call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'unknown field')
             
       end select
       
    end do
    
    call h5r%closeFile                               ! close hdf5 file

    ! check range (make sure uint8 from hdf5 file is correctly translated into Fortran integer)

    if ( any(Snow_Cover  < uint8_min) .or.          &
         any(Snow_Cover  > uint8_max) .or.          &
         any(Clear_Index < uint8_min) .or.          &
         any(Clear_Index > uint8_max) .or.          &
         any(Basic_QA    < uint8_min) .or.          &
         any(Basic_QA    > uint8_max)       ) then
    
       err_msg = 'unexpected range in data from hdf5 file'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       
    end if
    
    ! -------------------------------------
    !
    ! apply QC and put SCF obs into output array
    
    CMG_lon = SCF_nodata                             ! initialize
    CMG_lat = SCF_nodata                             ! initialize
    CMG_SCF = SCF_nodata                             ! initialize

    kk      = 0                                      ! initialize counter for "good" data

    do ii=1,N_lon
       do jj=1,N_lat
          
          ! note: Snow_Cover >= 0 per range check above, no need to check for minimum 
          
          keep_data =                                                                                          &  
               ( Snow_Cover( ii,jj) <= qc_snow_cover_max                                             )  .and.  &  ! 0<=SCF<=100            (1)
               ( Clear_Index(ii,jj) >  qc_clear_index_min                                            )  .and.  &  ! sufficiently clear sky (2)
               ( Clear_Index(ii,jj) <= qc_clear_index_max                                            )  .and.  &  ! 0<=CI<=100             (3)
               ( Basic_QA(   ii,jj) == qc_basic_qa_good   .or.  Basic_QA(ii,jj) == qc_basic_qa_other )            ! keep "good" or "other" (4)
           
          ! (1)  excludes "no decision", "night", "lake", "ocean", "fill", etc; cloud is not
          !       flagged (cloudy cells have low Clear_Index); Antarctica has Snow_Cover=100
          ! (2)  Snow_Cover and Clear_Index are percent of all obs in grid cell
          ! (3)  excludes Antarctica (Clear_Index=243) and other flag values
          ! (4)  Basic_QA key as in the CMG file attributes and the VNP10C1 v2 user guide;
          !       "other" = low illumination (70<=SZA<85 deg); must be kept to retain most
          !       high-latitude winter obs (as with MODIS reader); Basic_QA=1 ("poor") and 2 ("bad")
          !       are excluded because Basic_QA=1 obs agree poorly with MODIS (15 Jan 2020 comparison)
          
          if (keep_data) then

             kk = kk + 1
             
             ! raw SCF value is percent of all obs in grid cell, need to normalize with Clear_Index;
             ! cap at 1 because VIIRS Snow_Cover can exceed Clear_Index by 1 (rounding)
             
             CMG_SCF(kk) = min( 1., real(Snow_Cover(ii,jj))/real(Clear_Index(ii,jj)) )
             
             CMG_lon(kk) = lon_c(ii)
             CMG_lat(kk) = lat_c(jj)
             
          end if
          
       end do
    end do
    
    N_good_data = kk
    
    if (logit)  write (logunit,*) 'N_good_data = ', N_good_data
        
    deallocate(lat_c)
    deallocate(lon_c)
    
    deallocate(lat_ind)
    deallocate(lon_ind)

    deallocate(Snow_Cover )
    deallocate(Clear_Index)
    deallocate(Basic_QA   )

  end subroutine read_VIIRS_SCF_hdf

  
  ! *****************************************************************

  subroutine read_obs_SMAP_FT( date_time, N_catf, this_obs_param,            &
       dtstep_assim, tile_coord_f, obs2tile_grid_f, tile_grid_g_ESMF,        &
       N_tile_in_cell_ij, tile_num_in_cell_ij, write_obslog,                 &
       found_obs, SMAP_data, std_SMAP_data, SMAP_lon, SMAP_lat, SMAP_time )
    
    ! read freeze/thaw (FT) data within the assimilation window from one or more 
    !  SMAP L2_SM_AP half-orbit h5 files  (or L3_FT_A files -- TO BE IMPLEMENTED)
    !
    ! this subroutine reads each species independently of the others; 
    ! TO DO: what if more than one flavor of FT data is read from SMAP?
    !
    ! reichle, 14 Nov 2014
    
    implicit none
    
    ! inputs:
    
    type(date_time_type), intent(in) :: date_time
    
    integer,              intent(in) :: N_catf, dtstep_assim

    type(obs_param_type), intent(in) :: this_obs_param

    type(tile_coord_type), dimension(:), pointer :: tile_coord_f  ! input
    
    type(grid_def_type),  intent(in) :: obs2tile_grid_f

    type(ESMF_Grid),     intent(in) :: tile_grid_g_ESMF   ! needed for obs-to-tile mapping in cube-sphere tile space        
    
    integer, dimension(obs2tile_grid_f%N_lon,obs2tile_grid_f%N_lat), intent(in) :: &
         N_tile_in_cell_ij
    
    integer, dimension(:,:,:), pointer :: tile_num_in_cell_ij   ! input

    logical,              intent(in) :: write_obslog

    ! outputs:
    
    logical, intent(out)                    :: found_obs

    real,    intent(out), dimension(N_catf) :: SMAP_data, std_SMAP_data
    real,    intent(out), dimension(N_catf) :: SMAP_lon,  SMAP_lat
    real*8,  intent(out), dimension(N_catf) :: SMAP_time                 ! J2000 seconds

    ! --------------------------------------

    ! local variables
    
    character(len=*),  parameter :: Iam = 'read_obs_SMAP_FT'

    character(4),      parameter :: J2000_epoch_id = 'TT12'    ! see date_time_util.F90

    ! SMAP data are stored in Yyyyy/Mmm/Ddd directories
    !
    ! Within each directory, there must be an ASCII text file that lists the h5 file 
    !  names of all files in the directory that are suitable for assimilation.
    ! These ASCII files must be named as follows:
    
    character(80), parameter :: fname_of_fname_list_L2_SM_AP_A = 'SMAP_L2_SM_AP_A_list.txt'
    character(80), parameter :: fname_of_fname_list_L2_SM_AP_D = 'SMAP_L2_SM_AP_D_list.txt'
    character(80), parameter :: fname_of_fname_list_L3_FT_A    = 'SMAP_L3_FT_A_list.txt'
    
    logical,   parameter :: tmp_debug    = .false.
    
    real,      parameter :: FT_min       = 0.  ! min allowed FT
    real,      parameter :: FT_max       = 1.  ! max allowed FT

    integer,   parameter :: dt_halforbit     = 50*60 ! seconds
    
    integer,   parameter :: N_halforbits_max = 15    ! max number of half-orbits per day
    
    integer,   parameter :: dtstep_assim_max = 10800 ! max allowed dtstep_assim [seconds]
    
    ! get max number of files to be read  (use 2*dt_halforbit just to be safe)
    
    integer,   parameter :: N_fnames_max =                                             &
         ceiling(real(N_halforbits_max)/86400.*real(dtstep_assim_max+2*dt_halforbit))
    
    ! --------------------------------------------

    type(hdf5read)       :: h5r
    
    logical              :: L2AP_files, keep_data, file_exists
    
    type(date_time_type) :: date_time_low,       date_time_upp
    type(date_time_type) :: date_time_low_fname, date_time_tmp

    integer              :: ii, jj, kk, nn
    integer              :: N_fnames, N_fnames_tmp, N_obs_tmp
    integer              :: dset_rank
    integer              :: ind_tile, ind_start, ind_end

    real                 :: tmpreal
    
    real*8               :: J2000_seconds_low, J2000_seconds_upp

    character( 12)       :: tmpstr12
    character( 15)       :: SMAP_date_time
    character( 16)       :: YYYYMMDD_HHMMSSz 
    character( 80)       :: fname_of_fname_list, tmpstr80
    character(300)       :: fname_tmp, tmp_err_msg

    character(100)       :: dset_name_lon,  dset_name_lat
    character(100)       :: dset_name_time, dset_name_ft, dset_name_ft_qual_flag

    character(200), dimension(2*N_halforbits_max)  :: fname_list  ! max 2 days of files

    integer,        dimension(7)                   :: dset_size
    integer,        dimension(N_fnames_max)        :: N_obs_kept
    integer,        dimension(N_catf)              :: N_obs_in_tile

    real,           dimension(:),     allocatable  :: tmp_lon, tmp_lat
    
    real,           dimension(:),     allocatable  :: tmp_ft

    real*8,         dimension(:),     allocatable  :: tmp_time

    integer,        dimension(:),     allocatable  :: tmp_ft_qual_flag

    integer,        dimension(:),     allocatable  :: tmp_tile_num

    character(len=400)           :: err_msg

    ! -------------------------------------------------------------------
    
    ! check inputs
    
    ! the subroutine makes sense only if dtstep_assim <= 3 hours
    !
    ! (this avoids that more than 2 different Yyyyy/Mmm/Ddd directories are needed
    !  and that the time mismatch between the observed Tb and the model forecast Tb 
    !  becomes excessive;  in future, add time interpolation of forecast Tb)
    
    if (dtstep_assim > dtstep_assim_max) then
       err_msg = 'dtstep_assim must not exceed 3 hours'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end  if
    
    ! initialize
    
    found_obs = .false.
    
    ! read L2_SM_AP or L3_FT_A files? 
    
    if     (index(this_obs_param%descr,'L2AP') /= 0) then
       
       L2AP_files = .true.                                  ! read SMAP L2_SM_AP files
       
    elseif (index(this_obs_param%descr,'L3FT') /= 0) then
       
       L2AP_files = .false.                                 ! read SMAP L3_FT_A files

    else
       
       err_msg = 'cannot interpret %descr'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)

    end if
 
        
    ! determine the name of the file that contain the relevant list of file names
    
    if     (L2AP_files .and. this_obs_param%orbit==1) then
       
       fname_of_fname_list = trim(fname_of_fname_list_L2_SM_AP_A)
       
    elseif (L2AP_files .and. this_obs_param%orbit==2) then
       
       fname_of_fname_list = trim(fname_of_fname_list_L2_SM_AP_D)
       
    else
       
       fname_of_fname_list = trim(fname_of_fname_list_L3_FT_A)
       
    end if
    
    ! ---------------------------
    !
    ! define h5 data set names
    
    if (L2AP_files) then
       
       ! L2_SM_AP
       
       dset_name_lon           = '/Soil_Moisture_Retrieval_Data/longitude'
       dset_name_lat           = '/Soil_Moisture_Retrieval_Data/latitude'
       
       dset_name_time          = '/Soil_Moisture_Retrieval_Data/spacecraft_overpass_time_seconds'

       dset_name_ft            = '/Soil_Moisture_Retrieval_Data/freeze_thaw_fraction'
       
       dset_name_ft_qual_flag  = '/Soil_Moisture_Retrieval_Data/NOT_YET_IMPLEMENTED'

    else
       
       ! L3FT

       err_msg = 'L3FT NOT YET IMPLEMENTED'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       
    end if
    
    ! ---------------------------
    !
    ! Define search interval for obs
    !
    !   [ date_time - dtstep_assim/2 + one_second, date_time + dtstep_assim/2 ]
    
    ! lower boundary
    
    date_time_low = date_time
    
    call augment_date_time( -dtstep_assim/2+1, date_time_low )
    
    J2000_seconds_low = datetime_to_J2000seconds( date_time_low, J2000_epoch_id )

    ! upper boundary
    
    date_time_upp = date_time

    call augment_date_time(  dtstep_assim/2,   date_time_upp )

    J2000_seconds_upp = datetime_to_J2000seconds( date_time_upp, J2000_epoch_id )

    ! -----------------------------------------------------------------
    !
    ! identify names of files that could contain data within the
    !  assimilation window [date_time_low,date_time_upp]

    date_time_low_fname = date_time_low
    
    call augment_date_time( -dt_halforbit, date_time_low_fname )
        
    ! read file with list of SMAP file names for first day
    
    call read_obs_fnames( date_time_low_fname, this_obs_param,                     &
         fname_of_fname_list, N_halforbits_max,                                    &
         N_fnames, fname_list(1:N_halforbits_max) )
    
    ! if needed, read file with list of SMAP file names for second day and add
    !  file names into "fname_list"
    
    if (date_time_low_fname%day /= date_time_upp%day) then
       
       call read_obs_fnames( date_time_upp, this_obs_param,                        &
            fname_of_fname_list, N_halforbits_max,                                 &
            N_fnames_tmp, fname_list((N_fnames+1):(N_fnames+N_halforbits_max)) )
       
       N_fnames = N_fnames + N_fnames_tmp
       
    end if

    ! ------------------------------------------------------------------
    
    ! extract names of files that could contain data within the assimilation
    !  window
    !
    ! sample file names:
    !
    !   Yyyyy/Mmm/Ddd/SMAP_L2_SM_AP_03073_D_20010730T193828_D04003_000.h5
    !                                       ||||||||||||||| 
    ! counter:   1         2         3         4         5         6
    !   1234567890123456789012345678901234567890123456789012345678901234567890

    if (L2AP_files) then
       
       ind_start = 37
       ind_end   = 51
       
    else
       
       ind_start = -9999999    ! TO DO: IMPLEMENT F3FT
       ind_end   = -9999999
       
    end if

    kk = 0
    
    do ii=1,N_fnames

       SMAP_date_time = fname_list(ii)(ind_start:ind_end)
       
       date_time_tmp = SMAPdatetime_to_DateTimeType( SMAP_date_time )

       ! check whether:  date_time_low_fname < date_time_tmp <= date_time_upp

       if ( datetime_lt_refdatetime( date_time_low_fname, date_time_tmp ) .and.        &
            datetime_le_refdatetime( date_time_tmp,       date_time_upp )       ) then 
          
          kk = kk+1

          ! there can be no more than N_fnames_max files that have data falling into the 
          ! assimilation window (see also dtstep_assim_max)
          
          if (kk>N_fnames_max) then
             err_msg = 'too many files  match assimilation window'
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          end if
          
          fname_list(kk) = fname_list(ii)
          
       end if
       
    end do  ! ii=1,N_fnames
    
    N_fnames = kk
    
    ! the "N_fnames" files of interest are now the first "N_fnames" entries
    !  in "fname_list"
    
    ! ---------------------------------------------------------
    !
    ! read and process data if files were found
    
    if (N_fnames==0) then
       
       ! no data files found
       
       SMAP_data     =      this_obs_param%nodata
       SMAP_lon      =      this_obs_param%nodata
       SMAP_lat      =      this_obs_param%nodata
       SMAP_time     = real(this_obs_param%nodata,kind(0.0D0))
       std_SMAP_data =      this_obs_param%nodata
       
    else
       
       ! initialize outputs
       
       SMAP_data = 0.
       SMAP_lon  = 0.
       SMAP_lat  = 0.
       SMAP_time = 0.0D0

       N_obs_in_tile  = 0  ! for normalization after mapping to tile and super-obs
       
       ! loop through files
              
       do kk=1,N_fnames
          
          ! open file
          
          fname_tmp = trim(this_obs_param%path) // '/' // fname_list(kk)
          
          if (logit) write(logunit,'(400A)') 'reading file: ' // trim(fname_tmp)
          
          inquire(file=fname_tmp, exist=file_exists)
          
          if (.not. file_exists) then
             
             err_msg = 'file does NOT exist'
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)             

          end if

          call h5r%openFile(fname_tmp)
          
          ! ------------------------------

          ! read h5 datasets

          tmp_err_msg = trim(Iam) // ': inconsistent dataset lengths'

          ! LONGITUDE: query dataset, record size, allocate space, read data
          
          if (tmp_debug .and. logit) write(logunit,*) trim(dset_name_lon)

          call h5r%queryDataset(dset_name_lon, dset_rank, dset_size)
          
          N_obs_tmp = dset_size(1)
          
          allocate(tmp_lon(N_obs_tmp))
          
          call h5r%readDataset(tmp_lon)
          
          ! LATITUDE: query dataset, check size, allocate space, read data
          
          if (tmp_debug .and. logit) write(logunit,*) trim(dset_name_lat)

          call h5r%queryDataset(dset_name_lat, dset_rank, dset_size)
          
          if (N_obs_tmp/=dset_size(1)) then
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, tmp_err_msg)
          end if
          
          allocate(tmp_lat(N_obs_tmp))

          call h5r%readDataset(tmp_lat)
                     
          ! TIME: query dataset, check size, allocate space, read data
          
          if (tmp_debug .and. logit) write(logunit,*) trim(dset_name_time)
          
          call h5r%queryDataset(dset_name_time, dset_rank, dset_size)
          
          if (N_obs_tmp/=dset_size(1)) then
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, tmp_err_msg)
          end if
          
          allocate(tmp_time(N_obs_tmp))

          call h5r%readDataset(tmp_time)

          ! FT: query dataset, check size, allocate space, read data
          
          if (tmp_debug .and. logit) write(logunit,*) trim(dset_name_ft)
          
          call h5r%queryDataset(dset_name_ft, dset_rank, dset_size)
          
          if (N_obs_tmp/=dset_size(1)) then
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, tmp_err_msg)
          end if
          
          allocate(tmp_ft(N_obs_tmp))
          
          call h5r%readDataset(tmp_ft)
          
          !! FT_QUAL_FLAG: query dataset, check size, allocate space, read data
          ! 
          !if (tmp_debug .and. logit) write(logunit,*) trim(dset_name_ft_qual_flag)
          !
          !call h5r%queryDataset(dset_name_ft_qual_flag, dset_rank, dset_size)
          ! 
          !if (N_obs_tmp/=dset_size(1)) then
          !   call ldas_abort(LDAS_GENERIC_ERROR, Iam, tmp_err_msg)
          !end if
          !
          !allocate(tmp_ft_qual_flag(N_obs_tmp))
          !
          !call h5r%readDataset(tmp_ft_qual_flag)

          
          ! close file
          
          call h5r%closeFile

          if (logit) write(logunit,*) 'done reading file'

          ! --------------------------------------------------------
          !
          ! eliminate obs outside desired time window, no-data-values and data 
          !  that fail initial QC
          ! keep track of how many obs survived from current file

          ! #####################################
          ! TO DO: 
          ! - use quality flag once available
          ! #####################################
          
          jj = 0
          
          if (L2AP_files) then
             
             do nn=1,N_obs_tmp
                
                !(mod(tmp_tb_qual_flag_1(nn),2)==0)    .and. & ! lowest bit must be 0
                
                keep_data =                                    &
                     (tmp_time(nn) >  J2000_seconds_low) .and. &
                     (tmp_time(nn) <= J2000_seconds_upp) .and. &
                     (tmp_ft(nn)   >  FT_min)            .and. & ! elim neg nodata
                     (tmp_ft(nn)   <  FT_max)                    ! elim unphysically large value
                
                if (keep_data) then
                   
                   jj=jj+1
                   
                   tmp_lon( jj) = tmp_lon( nn)
                   tmp_lat( jj) = tmp_lat( nn)
                   tmp_ft(  jj) = tmp_ft(  nn)
                   tmp_time(jj) = tmp_time(nn)
                   
                end if
                
             end do

          else
             
             ! L3FT
             
             err_msg = 'L3FT NOT YET IMPLEMENTED'
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)             
             
          end if  ! (L2AP_files)
          
          N_obs_kept(kk) = jj
          
          ! -------------------------------------------------
          !
          ! map obs to tiles
          !
          ! for each observation
          !     a) determine grid cell that contains lat/lon
          !     b) determine tile within grid cell that contains lat/lon
          
          if (N_obs_kept(kk)>0) then
              
             allocate(tmp_tile_num(N_obs_kept(kk)))
             
             call get_tile_num_for_obs(N_catf, tile_coord_f,               &
                  obs2tile_grid_f, tile_grid_g_ESMF,                       &
                  N_tile_in_cell_ij, tile_num_in_cell_ij,                  &
                  N_obs_kept(kk),                                          &
                  tmp_lat(1:N_obs_kept(kk)),                               &
                  tmp_lon(1:N_obs_kept(kk)),                               &
                  this_obs_param,                                          &
                  tmp_tile_num )
             
             ! --------------------------------------------------------------------------
             !
             ! Commented out the following block.  Similar blocks in the SMOS and SMAP Tb
             ! readers are no longer necessary.  Unlike the Tb obs, however, the FT obs are 
             ! on the M09 grid, and when the model is in the M36 grid, the block should 
             ! alter the result -- although probably not in a desirable way.  But at this 
             ! time, the reader has never been used for science, and it anyway would need 
             ! to be reviewed and probably fixed before it is ready for use.
             ! - reichle, 14 Oct 2026
             !
             !  ! make sure center-of-mass of tile that administers obs 
             !  !  is within EASEv2 M09 obs grid cell, discard obs otherwise
             !  !  (by setting tmp_tile_num to negative value)
             !  !
             !  ! this step eliminates SMAP obs that fall outside of the GEOS-5 
             !  ! land mask at M09 resolution
             !  !
             !  ! not sure what this does if model is run on tile space other than 
             !  ! EASEv2_M09 - reichle, 11 Nov 2014
             !  !
             !  ! It is not 100 percent clear why this piece code had been added
             !  !  at the time.
             !  ! Chances are that it had to do with land-water mask issues and the
             !  !  distortion of EASE grid cells at high latitudes, and/or Gabrielle's
             !  !  use of an M36 innovations integration to derive Tb scaling files
             !  !  for the M09 (SMAP) system.
             !  ! The problem with the piece of code is that it throws out far too many 
             !  !  obs (at all latitudes) if the tile space is coarse, e.g., that of the 
             !  !  1/2 deg Lat/Lon grids of MERRA or MERRA-2.
             !  ! The piece of code may no longer be needed because of improvements in
             !  !  the obs readers and in get_obs_pred(), but the impact of removing the
             !  !  code on the SMAP L4_SM system is not clear.  At this time, just prior
             !  !  to finalizing the L4_SM "validated release", keep the code for the 
             !  !  EASEv2 M09 and M36 tile spaces that are relevant for the L4_SM 
             !  !  system, but drop it for all other tile spaces.
             !  ! - reichle, 3 Feb 2016
             !  
             !  if   (                                                               &
             !       (index(obs2tile_grid_f%gridtype, 'EASEv2_M09')  /=0) .or.           &
             !       (index(obs2tile_grid_f%gridtype, 'EASEv2_M36')  /=0)       )  then
             !     
             !     do ii=1,N_obs_kept(kk)
             !        
             !        if (tmp_tile_num(ii)>0) then
             !           
             !           call MAPL_ease_convert('EASEv2_M09',        &
             !                tile_coord_f(tmp_tile_num(ii))%com_lat,  &
             !                tile_coord_f(tmp_tile_num(ii))%com_lon,  &
             !                M09_col_ind_tile, M09_row_ind_tile  )
             !           
             !           call MAPL_ease_convert('EASEv2_M09',        &
             !                tmp_lat(ii),                           &
             !                tmp_lon(ii),                           &
             !                M09_col_ind_obs,  M09_row_ind_obs  )
             !           
             !           if ( (nint(M09_col_ind_tile)/=nint(M09_col_ind_obs))  .or.     &
             !                (nint(M09_row_ind_tile)/=nint(M09_row_ind_obs))        )  &
             !                tmp_tile_num(ii) = -9999
             !           
             !        end if
             !        
             !     end do
             !
             ! end if
             !
             ! --------------------------------------------------------------------------

             
             ! compute super-obs for each tile from all obs w/in that tile
             !     (also eliminate observations that are not in domain)
             
             do ii=1,N_obs_kept(kk)
                
                ind_tile = tmp_tile_num(ii)   ! 1<=tmp_tile_num<=N_catf (unless nodata)
                
                if (ind_tile>0) then          ! this step eliminates obs outside domain
                
                   SMAP_data(ind_tile) = SMAP_data(ind_tile) + tmp_ft(  ii)
                   SMAP_lon( ind_tile) = SMAP_lon( ind_tile) + tmp_lon( ii)
                   SMAP_lat( ind_tile) = SMAP_lat( ind_tile) + tmp_lat( ii)
                   SMAP_time(ind_tile) = SMAP_time(ind_tile) + tmp_time(ii)
                   
                   N_obs_in_tile(ind_tile) = N_obs_in_tile(ind_tile) + 1
                   
                end if
                
             end do
             
             deallocate(tmp_tile_num)
             
          end if
          
          ! clean up
          
          if (allocated(tmp_lon         )) deallocate(tmp_lon         )
          if (allocated(tmp_lat         )) deallocate(tmp_lat         )
          if (allocated(tmp_time        )) deallocate(tmp_time        )
          if (allocated(tmp_ft          )) deallocate(tmp_ft          )
          if (allocated(tmp_ft_qual_flag)) deallocate(tmp_ft_qual_flag)
          
       end do  ! kk=1,N_fnames
          
       ! normalize
       
       do  ii=1,N_catf
          
          if (N_obs_in_tile(ii)>1) then
             
             tmpreal = real(N_obs_in_tile(ii))
             
             SMAP_data(ii) = SMAP_data(ii)/     tmpreal
             SMAP_lon( ii) = SMAP_lon( ii)/     tmpreal
             SMAP_lat( ii) = SMAP_lat( ii)/     tmpreal
             SMAP_time(ii) = SMAP_time(ii)/real(tmpreal,kind(0.0D0))
             
          elseif (N_obs_in_tile(ii)==0) then
             
             SMAP_data(ii) =      this_obs_param%nodata
             SMAP_lon( ii) =      this_obs_param%nodata
             SMAP_lat( ii) =      this_obs_param%nodata
             SMAP_time(ii) = real(this_obs_param%nodata,kind(0.0D0))
             
          end if
          
       end do
       
       ! --------------------------------
       
       ! set observation error standard deviation
       
       do ii=1,N_catf
          std_SMAP_data(ii) = this_obs_param%errstd
       end do
       
       ! --------------------------------
       
       if (any(N_obs_in_tile>0)) then
          
          found_obs = .true.
          
       else 
          
          found_obs = .false.
          
       end if
       
    end if  ! N_fnames==0
     
    ! -------------------------------------------------
    !
    ! write "obslog" file

    if (write_obslog) then

       YYYYMMDD_HHMMSSz = date_time2string(date_time)

       tmpstr80 = 'read_obs_SMAP_FT()'  ! name of this subroutine
              
       do kk=1,N_fnames
          
          fname_tmp = trim(this_obs_param%path) // fname_list(kk)
          
          write (tmpstr12,'(i12)') N_obs_kept(kk)    ! convert integer to string
          
          call add_to_obslog( YYYYMMDD_HHMMSSz, this_obs_param%descr, tmpstr80, &
               tmpstr12, fname_tmp )
          
       end do
       
    end if
    
    ! clean up
    
    if (logit) write (logunit,*) 'read_obs_SMAP_FT(): done.'
    
  end subroutine read_obs_SMAP_FT
  
  ! *****************************************************************

  ! *****************************************************************
  
  subroutine read_obs_SMAP_halforbit_Tb( date_time, N_catf, this_obs_param,  &
       dtstep_assim, tile_coord_f, obs2tile_grid_f, tile_grid_g_ESMF,        &
       N_tile_in_cell_ij, tile_num_in_cell_ij, write_obslog,                 &
       found_obs, SMAP_data, std_SMAP_data, SMAP_lon, SMAP_lat, SMAP_time )
    
    ! read brightness temperature data within the assimilation window from one or more 
    !  SMAP half-orbit h5 files (L1C, L1CE (Enhanced), or L2AP)
    !
    ! this subroutine reads each species independently of the others; 
    !  see subroutine turn_off_assim_SMAP_L1CTb() for avoiding the assimilation
    !  of redundant L1C_Tb observations when corresponding L2AP_Tb obs are assimilated
    !
    ! this subroutine is *not* meant to work for SMAP L3 files, but it could
    !  perhaps be extended to read soil moisture data from half-orbit h5 files
    !
    ! reichle, 17 Jan 2014
    ! reichle, 31 Jan 2014: added output of "SMAP_time"
    ! reichle, 31 May 2016: added stats check for L1C fore-minus-aft Tb differences
    ! reichle, 26 Dec 2017: added functionality for L1CE (Enhanced) files, incl. thinning
    ! reichle, 23 Jan 2018: removed stats check for L1C fore-minus-aft Tb differences;
    !                       use avg fore/aft timestamp so that fore and aft Tbs for same 
    !                         location are never used in different assimilation windows
    ! reichle, 22 Apr 2020: resurrected check for L1C fore-minus-aft Tb differences
    !                         after antenna-scan-angle (ASA) issues continued and the
    !                         SMAP Project declined to address these issues in L1 ops

    implicit none
        
    ! inputs:

    type(date_time_type), intent(in) :: date_time

    integer,              intent(in) :: N_catf, dtstep_assim

    type(obs_param_type), intent(in) :: this_obs_param

    type(tile_coord_type), dimension(:), pointer :: tile_coord_f  ! input
    
    type(grid_def_type),  intent(in) :: obs2tile_grid_f

    type(ESMF_Grid),     intent(in) :: tile_grid_g_ESMF   ! needed for obs-to-tile mapping in cube-sphere tile space
    
    integer, dimension(obs2tile_grid_f%N_lon,obs2tile_grid_f%N_lat), intent(in) :: &
         N_tile_in_cell_ij
    
    integer, dimension(:,:,:), pointer :: tile_num_in_cell_ij   ! input

    logical,              intent(in) :: write_obslog

    ! outputs:
    
    logical, intent(out)                    :: found_obs

    real,    intent(out), dimension(N_catf) :: SMAP_data, std_SMAP_data
    real,    intent(out), dimension(N_catf) :: SMAP_lon,  SMAP_lat
    real*8,  intent(out), dimension(N_catf) :: SMAP_time                 ! J2000 seconds

    ! --------------------------------------

    ! local variables
    
    character(4),      parameter :: J2000_epoch_id = 'TT12'    ! see date_time_util.F90
    
    ! SMAP data are stored in Yyyyy/Mmm/Ddd directories
    !
    ! Within each directory, there must be an ASCII text file that lists the h5 file 
    !  names of all files in the directory that are suitable for assimilation.
    ! These ASCII files must be named as follows:

    character(80), parameter :: fname_of_fname_list_L1C_TB_A   = 'SMAP_L1C_TB_A_list.txt'    
    character(80), parameter :: fname_of_fname_list_L1C_TB_D   = 'SMAP_L1C_TB_D_list.txt'    

    character(80), parameter :: fname_of_fname_list_L1C_TB_E_A = 'SMAP_L1C_TB_E_A_list.txt'    
    character(80), parameter :: fname_of_fname_list_L1C_TB_E_D = 'SMAP_L1C_TB_E_D_list.txt'    
    
    character(80), parameter :: fname_of_fname_list_L2_SM_AP_A = 'SMAP_L2_SM_AP_A_list.txt'
    character(80), parameter :: fname_of_fname_list_L2_SM_AP_D = 'SMAP_L2_SM_AP_D_list.txt'
    
    logical,   parameter :: tmp_debug    = .false.
    
    real,      parameter :: Tb_min       = 100.0  ! min allowed Tb       [K]
    real,      parameter :: Tb_max       = 320.0  ! max allowed Tb       [K]
    real,      parameter :: Tb_error_max  =  1.3  ! max allowed Tb error [K] 

    real,      parameter :: max_std_tb_fore_minus_aft = 20.  ! max std-dev L1C[E] fore-minus-aft Tb diffs

    integer,   parameter :: L1CE_spacing = 3  ! thinning of L1C_TB_E in units of 9-km indices ("3" => 27 km)
    
    ! temporarily shift lat/lon of obs for computation of nearest tile to
    ! avoid ambiguous assignment of M09 model tile within M36 obs grid cell
    ! (center of M36 grid cell is equidistant from at least two M09 model 
    !  tiles) -- reichle, 23 Aug 2013
    
    real,      parameter :: tmp_shift_lon    = 0.01
    real,      parameter :: tmp_shift_lat    = 0.005

    integer,   parameter :: dt_halforbit     = 50*60 ! seconds
    
    integer,   parameter :: N_halforbits_max = 15    ! max number of half-orbits per day

    integer,   parameter :: dtstep_assim_max = 10800 ! max allowed dtstep_assim [seconds]
    
    ! get max number of files to be read  (use 2*dt_halforbit just to be safe)
    
    integer,   parameter :: N_fnames_max =                                             &
         ceiling(real(N_halforbits_max)/86400.*real(dtstep_assim_max+2*dt_halforbit))

    ! --------------------------------------------

    type(hdf5read)       :: h5r

    logical              :: L1C_files, L1CE_files, hpol
    logical              :: L1CE_thinning, keep_data_1, keep_data_2, tmp_keep, file_exists

    type(date_time_type) :: date_time_low,       date_time_upp
    type(date_time_type) :: date_time_low_fname, date_time_tmp
    type(date_time_type) :: date_time_obs_beg

    integer              :: ii, jj, kk, nn, mm
    integer              :: N_fnames, N_fnames_tmp, N_obs_tmp
    integer              :: dset_rank
    integer              :: ind_tile, ind_start, ind_end

    real                 :: tmpreal
    real                 :: tmp_tb_diff, tmp_tb_diff_Sum, tmp_tb_diff_SumOfSq, tmp_var

    real*8               :: J2000_seconds_low, J2000_seconds_upp

    character(  2)       :: orbit_tag
    character( 12)       :: tmpstr12
    character( 15)       :: SMAP_date_time
    character( 16)       :: YYYYMMDD_HHMMSSz 
    character( 80)       :: fname_of_fname_list, tmpstr80
    character(300)       :: fname_tmp, tmp_err_msg

    character(100)       :: dset_name_lon,    dset_name_lat
    character(100)       :: dset_name_col,    dset_name_row
    
    character(100)       :: dset_name_time_1, dset_name_tb_1, dset_name_tb_qual_flag_1, dset_name_tb_error_1
    character(100)       :: dset_name_time_2, dset_name_tb_2, dset_name_tb_qual_flag_2, dset_name_tb_error_2

    character(200), dimension(2*N_halforbits_max)  :: fname_list  ! max 2 days of files

    integer,        dimension(7)                   :: dset_size
    integer,        dimension(N_fnames_max)        :: N_obs_kept
    integer,        dimension(N_catf)              :: N_obs_in_tile

    real,           dimension(:),     allocatable  :: tmp_lon, tmp_lat

    integer,        dimension(:),     allocatable  :: tmp_col, tmp_row
    
    real,           dimension(:),     allocatable  :: tmp_tb_1
    real,           dimension(:),     allocatable  :: tmp_tb_2
    
    real*8,         dimension(:),     allocatable  :: tmp_time_1
    real*8,         dimension(:),     allocatable  :: tmp_time_2

    integer,        dimension(:),     allocatable  :: tmp_tb_qual_flag_1
    integer,        dimension(:),     allocatable  :: tmp_tb_qual_flag_2

    real,           dimension(:),     allocatable  :: tmp_tb_error_1
    real,           dimension(:),     allocatable  :: tmp_tb_error_2
    
    integer,        dimension(:),     allocatable  :: tmp_tile_num

    character(len=*), parameter :: Iam = 'read_obs_SMAP_halforbit_Tb'
    character(len=400) :: err_msg

    ! -------------------------------------------------------------------
    
    ! initialize
    
    found_obs = .false.

    ! determine operating time range of sensor

    date_time_obs_beg = date_time_type(2015, 3,31, 0, 0, 0,-9999,-9999)

    ! return if date_time falls outside operating time range

    if (datetime_lt_refdatetime(date_time, date_time_obs_beg))  return

    ! ----------------

    ! check inputs
    
    ! the subroutine makes sense only if dtstep_assim <= 3 hours
    !
    ! (this avoids that more than 2 different Yyyyy/Mmm/Ddd directories are needed
    !  and that the time mismatch between the observed Tb and the model forecast Tb 
    !  becomes excessive;  in future, add time interpolation of forecast Tb)
    
    if (dtstep_assim > dtstep_assim_max) then
       err_msg = 'dtstep_assim must not exceed 3 hours'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if
    
    
    ! read Tbs from L1C_TB, L1C_TB_E, or L2_SM_AP files? 

    L1CE_thinning = .false.   ! initialize

    if     (index(this_obs_param%descr,'L1C') /= 0) then
       
       if (index(this_obs_param%descr,'_E')  /= 0) then       
          
          L1CE_files = .true.                                 ! read SMAP L1C_TB_E (Enhanced) files
          L1C_files  = .false.
                    
          if (index(this_obs_param%descr,'_E27')  /= 0)  L1CE_thinning = .true.       
          
       else
          
          L1C_files  = .true.                                 ! read SMAP L1C_TB (standard) files
          L1CE_files = .false.       
          
       end if
       
    elseif (index(this_obs_param%descr,'L2AP') /= 0) then
       
       L1C_files  = .false.                                ! read SMAP L2_SM_AP files
       L1CE_files = .false.

    else

       err_msg = 'cannot interpret %descr'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)

    end if
 
        
    ! read ascending or descending files? 
    
    tmp_err_msg = 'inconsistent %descr and %orbit'
    
    if     (index(this_obs_param%descr,'_A') /=0 ) then
       
       orbit_tag = '_A'
       
       if (this_obs_param%orbit/=1) then
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, tmp_err_msg)
       end if
       
    elseif (index(this_obs_param%descr,'_D') /=0 ) then
       
       orbit_tag = '_D'
       
       if (this_obs_param%orbit/=2) then
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, tmp_err_msg)
       end if
       
    else
       
       err_msg = 'unknown %descr or %orbit'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       
    end if

    ! determine the name of the file that contains the relevant list of file names
    
    if     (this_obs_param%orbit==1) then       ! ascending
       
       if     (L1C_files)  then
          
          fname_of_fname_list = trim(fname_of_fname_list_L1C_TB_A)
          
       elseif (L1CE_files) then
          
          fname_of_fname_list = trim(fname_of_fname_list_L1C_TB_E_A)
          
       else
          
          fname_of_fname_list = trim(fname_of_fname_list_L2_SM_AP_A)
          
       end if
       
    elseif (this_obs_param%orbit==2) then       ! descending
       
       if     (L1C_files)  then
          
          fname_of_fname_list = trim(fname_of_fname_list_L1C_TB_D)
          
       elseif (L1CE_files) then
          
          fname_of_fname_list = trim(fname_of_fname_list_L1C_TB_E_D)
          
       else
          
          fname_of_fname_list = trim(fname_of_fname_list_L2_SM_AP_D)
          
       end if
       
    else
       
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'unknown obs type')

    end if
        
    ! need h-pol or v-pol?
    
    if     (this_obs_param%pol==1) then
       
       hpol = .true.
       
    elseif (this_obs_param%pol==2) then
       
       hpol = .false.
       
    else
       
       err_msg = 'Problem with polarization'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       
    end if


    ! ---------------------------
    !
    ! define h5 data set names
    
    if (L1C_files .or. L1CE_files) then
       
       ! L1C_TB or L1_C_TB_E
       
       dset_name_lon               = '/Global_Projection/cell_lon'
       dset_name_lat               = '/Global_Projection/cell_lat'

       dset_name_col               = '/Global_Projection/cell_column'
       dset_name_row               = '/Global_Projection/cell_row'

       dset_name_time_1            = '/Global_Projection/cell_tb_time_seconds_fore'
       dset_name_time_2            = '/Global_Projection/cell_tb_time_seconds_aft'

       if (hpol) then
          
          dset_name_tb_1           = '/Global_Projection/cell_tb_h_fore'
          dset_name_tb_2           = '/Global_Projection/cell_tb_h_aft'
          
          dset_name_tb_qual_flag_1 = '/Global_Projection/cell_tb_qual_flag_h_fore'
          dset_name_tb_qual_flag_2 = '/Global_Projection/cell_tb_qual_flag_h_aft'
          
          dset_name_tb_error_1     = '/Global_Projection/cell_tb_error_h_fore'
          dset_name_tb_error_2     = '/Global_Projection/cell_tb_error_h_aft'
          
       else
          
          dset_name_tb_1           = '/Global_Projection/cell_tb_v_fore'
          dset_name_tb_2           = '/Global_Projection/cell_tb_v_aft'
          
          dset_name_tb_qual_flag_1 = '/Global_Projection/cell_tb_qual_flag_v_fore'
          dset_name_tb_qual_flag_2 = '/Global_Projection/cell_tb_qual_flag_v_aft'
          
          dset_name_tb_error_1     = '/Global_Projection/cell_tb_error_v_fore'
          dset_name_tb_error_2     = '/Global_Projection/cell_tb_error_v_aft'
 
       end if
       
    else  
       
       ! L2_SM_AP
       
       dset_name_lon               = '/Soil_Moisture_Retrieval_Data/longitude'
       dset_name_lat               = '/Soil_Moisture_Retrieval_Data/latitude'
       
       dset_name_time_1            = '/Soil_Moisture_Retrieval_Data/spacecraft_overpass_time_seconds'
       dset_name_time_2            = ''  ! *not* used

       if (hpol) then
          
          dset_name_tb_1           = '/Soil_Moisture_Retrieval_Data/tb_h_disaggregated'
          dset_name_tb_2           = ''  ! *not* used
          
          dset_name_tb_qual_flag_1 = '/Soil_Moisture_Retrieval_Data/tb_h_disaggregated_qual_flag'
          dset_name_tb_qual_flag_2 = ''  ! *not* used
          
       else
          
          dset_name_tb_1           = '/Soil_Moisture_Retrieval_Data/tb_v_disaggregated'
          dset_name_tb_2           = ''  ! *not* used
          
          dset_name_tb_qual_flag_1 = '/Soil_Moisture_Retrieval_Data/tb_v_disaggregated_qual_flag'
          dset_name_tb_qual_flag_2 = ''  ! *not* used
          
       end if
       
    end if
    
    ! ---------------------------
    !
    ! Define search interval for obs
    !
    !   [ date_time - dtstep_assim/2 + one_second, date_time + dtstep_assim/2 ]

    ! lower boundary
    
    date_time_low = date_time
    
    call augment_date_time( -dtstep_assim/2+1, date_time_low )

    J2000_seconds_low = datetime_to_J2000seconds( date_time_low, J2000_epoch_id )

    ! upper boundary
    
    date_time_upp = date_time

    call augment_date_time(  dtstep_assim/2,   date_time_upp )

    J2000_seconds_upp = datetime_to_J2000seconds( date_time_upp, J2000_epoch_id )

    ! -----------------------------------------------------------------
    !
    ! identify names of files that could contain data within the
    !  assimilation window [date_time_low,date_time_upp]

    date_time_low_fname = date_time_low
    
    call augment_date_time( -dt_halforbit, date_time_low_fname )
        
    ! read file with list of SMAP file names for first day
    
    call read_obs_fnames( date_time_low_fname, this_obs_param,                     &
         fname_of_fname_list, N_halforbits_max,                                    &
         N_fnames, fname_list(1:N_halforbits_max) )
    
    ! if needed, read file with list of SMAP file names for second day and add
    !  file names into "fname_list"
    
    if (date_time_low_fname%day /= date_time_upp%day) then
       
       call read_obs_fnames( date_time_upp, this_obs_param,                        &
            fname_of_fname_list, N_halforbits_max,                                 &
            N_fnames_tmp, fname_list((N_fnames+1):(N_fnames+N_halforbits_max)) )
       
       N_fnames = N_fnames + N_fnames_tmp
       
    end if

    ! ------------------------------------------------------------------
    
    ! extract names of files that could contain data within the assimilation
    !  window
    !
    ! sample file names:
    !                                     ||||||||||||||| 
    !   Yyyyy/Mmm/Ddd/SMAP_L1C_TB_03027_D_20010727T160914_D04003_000.h5
    !
    !                                       ||||||||||||||| 
    !   Yyyyy/Mmm/Ddd/SMAP_L1C_TB_E_03027_D_20010727T160914_D04003_000.h5
    !   Yyyyy/Mmm/Ddd/SMAP_L2_SM_AP_03073_D_20010730T193828_D04003_000.h5
    !                                       ||||||||||||||| 
    ! counter:   1         2         3         4         5         6
    !   1234567890123456789012345678901234567890123456789012345678901234567890

    if (L1C_files) then
       
       ind_start = 35
       ind_end   = 49

    else  ! L1CE or L2AP files
       
       ind_start = 37
       ind_end   = 51
       
    end if

    kk = 0
    
    do ii=1,N_fnames

       SMAP_date_time = fname_list(ii)(ind_start:ind_end)
       
       date_time_tmp = SMAPdatetime_to_DateTimeType( SMAP_date_time )

       ! check whether:  date_time_low_fname < date_time_tmp <= date_time_upp

       if ( datetime_lt_refdatetime( date_time_low_fname, date_time_tmp ) .and.        &
            datetime_le_refdatetime( date_time_tmp,       date_time_upp )       ) then 
          
          kk = kk+1

          ! there can be no more than N_fnames_max files that have data falling into the 
          ! assimilation window (see also dtstep_assim_max)

          if (kk>N_fnames_max) then
             err_msg = 'too many files  match assimilation window'
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          end if

          fname_list(kk) = fname_list(ii)
          
       end if
       
    end do  ! ii=1,N_fnames
    
    N_fnames = kk

    ! the "N_fnames" files of interest are now the first "N_fnames" entries
    !  in "fname_list"
    
    ! ---------------------------------------------------------
    !
    ! read and process data if files were found

    if (N_fnames==0) then
       
       ! no data files found
       
       SMAP_data     =      this_obs_param%nodata
       SMAP_lon      =      this_obs_param%nodata
       SMAP_lat      =      this_obs_param%nodata
       SMAP_time     = real(this_obs_param%nodata,kind(0.0D0))
       std_SMAP_data =      this_obs_param%nodata
       
    else
       
       ! initialize outputs
       
       SMAP_data = 0.
       SMAP_lon  = 0.
       SMAP_lat  = 0.
       SMAP_time = 0.0D0

       N_obs_in_tile  = 0  ! for normalization after mapping to tile and super-obs
       
       ! loop through files
              
       do kk=1,N_fnames
          
          ! open file
          
          fname_tmp = trim(this_obs_param%path) // '/' // fname_list(kk)
          
          if (logit) write(logunit,'(400A)') 'reading file: ' // trim(fname_tmp)
          
          inquire(file=fname_tmp, exist=file_exists)
          
          if (.not. file_exists) then
             
             err_msg = 'file does NOT exist'
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)             

          end if

          call h5r%openFile(fname_tmp)
          
          ! ------------------------------

          ! read h5 datasets

          tmp_err_msg = 'read_obs_SMAP_halforbit_Tb(): inconsistent dataset lengths'

          ! LONGITUDE: query dataset, record size, allocate space, read data
          
          if (tmp_debug .and. logit) write(logunit,*) trim(dset_name_lon)

          call h5r%queryDataset(dset_name_lon, dset_rank, dset_size)
          
          N_obs_tmp = dset_size(1)
          
          allocate(tmp_lon(N_obs_tmp))
          
          call h5r%readDataset(tmp_lon)
          
          ! LATITUDE: query dataset, check size, allocate space, read data
          
          if (tmp_debug .and. logit) write(logunit,*) trim(dset_name_lat)

          call h5r%queryDataset(dset_name_lat, dset_rank, dset_size)
          
          if (N_obs_tmp/=dset_size(1)) then
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, tmp_err_msg)
          end if
          
          allocate(tmp_lat(N_obs_tmp))

          call h5r%readDataset(tmp_lat)

          if (L1CE_thinning) then  ! need to read column and row indices

             ! COLUMN: query dataset, record size, allocate space, read data
             
             if (tmp_debug .and. logit) write(logunit,*) trim(dset_name_col)
             
             call h5r%queryDataset(dset_name_col, dset_rank, dset_size)
             
             if (N_obs_tmp/=dset_size(1)) then
                call ldas_abort(LDAS_GENERIC_ERROR, Iam, tmp_err_msg)
             end if
             
             allocate(tmp_col(N_obs_tmp))
             
             call h5r%readDataset(tmp_col)
             
             ! ROW: query dataset, check size, allocate space, read data
             
             if (tmp_debug .and. logit) write(logunit,*) trim(dset_name_row)
             
             call h5r%queryDataset(dset_name_row, dset_rank, dset_size)
             
             if (N_obs_tmp/=dset_size(1)) then
                call ldas_abort(LDAS_GENERIC_ERROR, Iam, tmp_err_msg)
             end if
             
             allocate(tmp_row(N_obs_tmp))
             
             call h5r%readDataset(tmp_row)

          end if
                     
          ! TIME_1: query dataset, check size, allocate space, read data
          
          if (tmp_debug .and. logit) write(logunit,*) trim(dset_name_time_1)
          
          call h5r%queryDataset(dset_name_time_1, dset_rank, dset_size)
          
          if (N_obs_tmp/=dset_size(1)) then
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, tmp_err_msg)
          end if
          
          allocate(tmp_time_1(N_obs_tmp))

          call h5r%readDataset(tmp_time_1)

          ! TB_1: query dataset, check size, allocate space, read data
          
          if (tmp_debug .and. logit) write(logunit,*) trim(dset_name_tb_1)
          
          call h5r%queryDataset(dset_name_tb_1, dset_rank, dset_size)
          
          if (N_obs_tmp/=dset_size(1)) then
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, tmp_err_msg)
          end if
          
          allocate(tmp_tb_1(N_obs_tmp))

          call h5r%readDataset(tmp_tb_1)

          ! TB_QUAL_FLAG_1: query dataset, check size, allocate space, read data
          
          if (tmp_debug .and. logit) write(logunit,*) trim(dset_name_tb_qual_flag_1)

          call h5r%queryDataset(dset_name_tb_qual_flag_1, dset_rank, dset_size)
          
          if (N_obs_tmp/=dset_size(1)) then
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, tmp_err_msg)
          end if
          
          allocate(tmp_tb_qual_flag_1(N_obs_tmp))

          call h5r%readDataset(tmp_tb_qual_flag_1)

          ! TB_ERROR_1: query dataset, check size, allocate space, read data
          
          if (tmp_debug .and. logit) write(logunit,*) trim(dset_name_tb_error_1)
          
          call h5r%queryDataset(dset_name_tb_error_1, dset_rank, dset_size)

          if (N_obs_tmp/=dset_size(1)) then
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, tmp_err_msg)
          end if
          
          allocate(tmp_tb_error_1(N_obs_tmp))
          
          call h5r%readDataset(tmp_tb_error_1)

          ! for L1C_TB or L1C_TB_E files also read "aft"

          if (L1C_files .or. L1CE_files) then
             
             ! *_1 = "fore"
             ! *_2 = "aft"

             ! TIME_2: query dataset, check size, allocate space, read data
             
             if (tmp_debug .and. logit) write(logunit,*) trim(dset_name_time_2)

             call h5r%queryDataset(dset_name_time_2, dset_rank, dset_size)
             
             if (N_obs_tmp/=dset_size(1)) then
                call ldas_abort(LDAS_GENERIC_ERROR, Iam, tmp_err_msg)
             end if
             
             allocate(tmp_time_2(N_obs_tmp))

             call h5r%readDataset(tmp_time_2)

             ! TB_2: query dataset, check size, allocate space, read data
             
             if (tmp_debug .and. logit) write(logunit,*) trim(dset_name_tb_2)
             
             call h5r%queryDataset(dset_name_tb_2, dset_rank, dset_size)
             
             if (N_obs_tmp/=dset_size(1)) then
                call ldas_abort(LDAS_GENERIC_ERROR, Iam, tmp_err_msg)
             end if

             allocate(tmp_tb_2(N_obs_tmp))

             call h5r%readDataset(tmp_tb_2)
             
             ! TB_QUAL_FLAG_2: query dataset, check size, allocate space, read data
             
             if (tmp_debug .and. logit) write(logunit,*) trim(dset_name_tb_qual_flag_2)
             
             call h5r%queryDataset(dset_name_tb_qual_flag_2, dset_rank, dset_size)
             
             if (N_obs_tmp/=dset_size(1)) then
                call ldas_abort(LDAS_GENERIC_ERROR, Iam, tmp_err_msg)
             end if
             
             allocate(tmp_tb_qual_flag_2(N_obs_tmp))
             
             call h5r%readDataset(tmp_tb_qual_flag_2)
             
             ! TB_ERROR_2: query dataset, check size, allocate space, read data
             
             if (tmp_debug .and. logit) write(logunit,*) trim(dset_name_tb_error_2)
             
             call h5r%queryDataset(dset_name_tb_error_2, dset_rank, dset_size)
             
             if (N_obs_tmp/=dset_size(1)) then
                call ldas_abort(LDAS_GENERIC_ERROR, Iam, tmp_err_msg)
             end if

             allocate(tmp_tb_error_2(N_obs_tmp))
             
             call h5r%readDataset(tmp_tb_error_2)
             
          end if
          
          ! close file
          
          call h5r%closeFile

          if (logit) write(logunit,*) 'done reading file'

          ! --------------------------------------------------------
          !
          ! eliminate obs outside desired time window, no-data-values and data 
          !  that fail initial QC
          ! keep track of how many obs survived from current file

          ! #####################################
          ! TO DO: 
          ! - refine use of quality flag?
          ! - how to QC for proximity to water body? 
          ! - anything else missing that is done for SMOS 
          !        (either in preproc or in obs reader)??
          ! #####################################
          
          jj = 0

          if (L1C_files .or. L1CE_files) then

             ! initialize stats check for fore-minus-aft Tb diffs

             mm = 0
             
             tmp_tb_diff_Sum     = 0.
             tmp_tb_diff_SumOfSq = 0.

             do nn=1,N_obs_tmp

                ! QC

                keep_data_1 =                                                 &
                     (mod(tmp_tb_qual_flag_1(nn),2) == 0           )  .and.   &   ! lowest bit must be 0
                     (    tmp_tb_error_1(    nn)    <= Tb_error_max)  .and.   &   ! elim data w. large tb_error  
                     (    tmp_tb_1(          nn)    >  Tb_min      )  .and.   &   ! elim neg nodata
                     (    tmp_tb_1(          nn)    <  Tb_max      )              ! elim huge pos nodata
                
                keep_data_2 =                                                 &
                     (mod(tmp_tb_qual_flag_2(nn),2) == 0           )  .and.   &   ! lowest bit must be 0
                     (    tmp_tb_error_2(    nn)    <= Tb_error_max)  .and.   &   ! elim data w. large tb_error 
                     (    tmp_tb_2(          nn)    >  Tb_min      )  .and.   &   ! elim neg nodata
                     (    tmp_tb_2(          nn)    <  Tb_max      )              ! elim huge pos nodata

                ! thinning of L1C_TB_E obs
                
                if (L1CE_thinning) then
                   
                   tmp_keep =                                          &
                        ( mod(tmp_col(nn),L1CE_spacing) == 1 )  .and.  &
                        ( mod(tmp_row(nn),L1CE_spacing) == 1 )        
                   
                   keep_data_1 = keep_data_1 .and. tmp_keep
                   keep_data_2 = keep_data_2 .and. tmp_keep
                   
                end if

                ! compute fore and aft average, put into "tb_1", "tmp_time_1"
                
                if     (keep_data_1 .and. keep_data_2) then
                   
                   ! Compute stats for fore-minus-aft Tb differences.
                   ! Excessive diffs are found in bad L1C_TB files, which occur 
                   ! occasionally due to bad ANT_AZ files in L1B processing.
                   ! Includes ALL SURFACES!!!
                   ! - reichle, 22 Apr 2020 (resurrected)
                   ! - reichle, 16 Oct 2020 (bug fix: do stats first, then avg)
                   
                   mm=mm+1
                   
                   tmp_tb_diff         = tmp_tb_1(nn) - tmp_tb_2(nn) 
                   
                   tmp_tb_diff_Sum     = tmp_tb_diff_Sum     + tmp_tb_diff
                   tmp_tb_diff_SumOfSq = tmp_tb_diff_SumOfSq + tmp_tb_diff**2
                   
                   ! put average of "fore" and "aft" into "tb_1", "tmp_time_1"
                   
                   tmp_tb_1(  nn) = 0.5  *( tmp_tb_1(  nn) + tmp_tb_2(  nn) )
                   tmp_time_1(nn) = 0.5D0*( tmp_time_1(nn) + tmp_time_2(nn) ) 
                   
                elseif (keep_data_2)                   then

                   ! put "aft" data into "tb_1", "tmp_time_1"
                   
                   tmp_tb_1(  nn) = tmp_tb_2(  nn)
                   tmp_time_1(nn) = tmp_time_2(nn)

                else

                   ! nothing to do here
                   ! - if only keep_data_1 is true  (tmp_tb_1 and tmp_time_1 are already as needed)
                   ! - if both keep_data_1 and keep_data_2 are false  (next if block ignores data)
                   
                end if

                ! apply QC and thinning, ensure that time stamp is within assimilation window
                
                if ( (keep_data_1 .or. keep_data_2)        .and.           & 
                     (tmp_time_1(nn) >  J2000_seconds_low) .and.           &
                     (tmp_time_1(nn) <= J2000_seconds_upp)                 &
                     )                                             then
                   
                   jj=jj+1
                   
                   tmp_lon(   jj) = tmp_lon(nn)
                   tmp_lat(   jj) = tmp_lat(nn)
                   tmp_tb_1(  jj) = tmp_tb_1(  nn)
                   tmp_time_1(jj) = tmp_time_1(nn)
                   
                end if
                
             end do
             
             ! finalize stats check for fore-minus-aft differences (ALL SURFACES!!!)
             ! - reichle, 22 Apr 2020 (resurrected)
             
             if (mm>1) then
                
                tmp_var = ( tmp_tb_diff_SumOfSq - (tmp_tb_diff_Sum**2)/real(mm) )/(real(mm-1))
                
                if ( tmp_var > max_std_tb_fore_minus_aft**2 ) then
                   
                   write(err_msg, '(e12.5)') sqrt(tmp_var) 
                   
                   err_msg =                                                                                      &
                        'Ignoring ALL obs in halforbit file b/c of excessive std-dev in fore-minus-aft Tbs. ' //  &
                        'std-dev( tb_fore - tb_aft ) = ' // trim(err_msg)
                   
                   call ldas_warn(LDAS_GENERIC_WARNING, Iam, err_msg)
                   
                   jj = 0  ! results in N_obs_kept=0 below
                   
                end if

             end if

          else  ! L2_SM_AP
             
             do nn=1,N_obs_tmp
                
                keep_data_1 =                                    &
                     (mod(tmp_tb_qual_flag_1(nn),2)==0)    .and. & ! lowest bit must be 0
                     (tmp_time_1(nn) >  J2000_seconds_low) .and. &
                     (tmp_time_1(nn) <= J2000_seconds_upp) .and. &
                     (tmp_tb_1(nn)   >  Tb_min)            .and. & ! elim neg nodata
                     (tmp_tb_1(nn)   <  Tb_max)                    ! elim huge pos nodata
                
                if (keep_data_1) then
                   
                   jj=jj+1
                   
                   tmp_lon(   jj) = tmp_lon(   nn)
                   tmp_lat(   jj) = tmp_lat(   nn)
                   tmp_tb_1(  jj) = tmp_tb_1(  nn)
                   tmp_time_1(jj) = tmp_time_1(nn)
                   
                end if
                
             end do
             
          end if  ! (L1C_files .or. L1CE_files)
          
          N_obs_kept(kk) = jj
             
          ! -------------------------------------------------
          !
          ! map obs to tiles
          !
          ! for each observation
          !     a) determine grid cell that contains lat/lon
          !     b) determine tile within grid cell that contains lat/lon
          
          if (N_obs_kept(kk)>0) then
             
             allocate(tmp_tile_num(N_obs_kept(kk)))

             ! shift M36 obs lat/lon for proper assignment if tile space M09/M03/M01 (tiles nest in M36)
             
             if (L1C_files .and.                                                   &   ! M36 obs and M09, M03, or M01 tile space
                  (                                                                &   
                  index(obs2tile_grid_f%gridtype, 'EASEv2_M09')  /=0 .or.          &
                  index(obs2tile_grid_f%gridtype, 'EASEv2-M09')  /=0 .or.          &   ! allow outdated grid name only for M09
                  index(obs2tile_grid_f%gridtype, 'EASEv2_M03')  /=0 .or.          &
                  index(obs2tile_grid_f%gridtype, 'EASEv2_M01')  /=0               &
                  )                                                                &
                  )                                                         then
             
                ! temporarily shift lat/lon of obs for computation of nearest tile to
                ! avoid ambiguous assignment of M09 model tile within M36 obs grid cell
                ! (center of M36 grid cell is equidistant from at least two M09 model 
                !  tiles) -- reichle, 23 Aug 2013
                
                call get_tile_num_for_obs(N_catf, tile_coord_f,               &
                     obs2tile_grid_f, tile_grid_g_ESMF,                       &
                     N_tile_in_cell_ij, tile_num_in_cell_ij,                  &
                     N_obs_kept(kk),                                          &
                     tmp_lat(1:N_obs_kept(kk)),                               &
                     tmp_lon(1:N_obs_kept(kk)),                               &
                     this_obs_param,                                          &
                     tmp_tile_num,                                            &
                     tmp_shift_lat, tmp_shift_lon )
                
             else
                
                call get_tile_num_for_obs(N_catf, tile_coord_f,               &
                     obs2tile_grid_f, tile_grid_g_ESMF,                       &
                     N_tile_in_cell_ij, tile_num_in_cell_ij,                  &
                     N_obs_kept(kk),                                          &
                     tmp_lat(1:N_obs_kept(kk)),                               &
                     tmp_lon(1:N_obs_kept(kk)),                               &
                     this_obs_param,                                          &
                     tmp_tile_num )
                
             end if
             
             ! --------------------------------------------------------------------------
             !
             ! the following block is no longer necessary, commented out
             ! - reichle, 14 Oct 2026
             !  ! 
             !  ! make sure center-of-mass of tile that administers obs 
             !  !  is within EASEv2 M36 obs grid cell, discard obs otherwise
             !  !  (by setting tmp_tile_num to negative value)
             !  !
             !  ! this step eliminates SMAP obs that fall outside of the GEOS-5 
             !  ! land mask at M09 resolution
             !  !
             !  ! not sure what this does if model is run on tile space other than 
             !  ! EASEv2_M09 - reichle, 11 Nov 2014
             !  !
             !  ! Bug fix - index used within loop should be "ii" (not "kk").
             !  ! For global runs the bug should have had only minimal impact.
             !  ! - reichle, 23 Apr 2015
             !  !
             !  ! It is not 100 percent clear why this piece code had been added
             !  !  at the time.
             !  ! Chances are that it had to do with land-water mask issues and the
             !  !  distortion of EASE grid cells at high latitudes, and/or Gabrielle's
             !  !  use of an M36 innovations integration to derive Tb scaling files
             !  !  for the M09 (SMAP) system.
             !  ! The problem with the piece of code is that it throws out far too many 
             !  !  obs (at all latitudes) if the tile space is coarse, e.g., that of the 
             !  !  1/2 deg Lat/Lon grids of MERRA or MERRA-2.
             !  ! The piece of code may no longer be needed because of improvements in
             !  !  the obs readers and in get_obs_pred(), but the impact of removing the
             !  !  code on the SMAP L4_SM system is not clear.  At this time, just prior
             !  !  to finalizing the L4_SM "validated release", keep the code for the 
             !  !  EASEv2 M09 and M36 tile spaces that are relevant for the L4_SM 
             !  !  system, but drop it for all other tile spaces.
             !  ! - reichle, 3 Feb 2016
             !  
             !  if   (                                                               &
             !       (index(obs2tile_grid_f%gridtype, 'EASEv2_M09')  /=0) .or.           &
             !       (index(obs2tile_grid_f%gridtype, 'EASEv2_M36')  /=0)       )  then
             !     
             !     do ii=1,N_obs_kept(kk)
             !        
             !        if (tmp_tile_num(ii)>0) then
             !           
             !           call MAPL_ease_convert('EASEv2_M36',        &
             !                tile_coord_f(tmp_tile_num(ii))%com_lat,  &
             !                tile_coord_f(tmp_tile_num(ii))%com_lon,  &
             !                M36_col_ind_tile, M36_row_ind_tile  )
             !           
             !           call MAPL_ease_convert('EASEv2_M36',        &
             !                tmp_lat(ii),                           &
             !                tmp_lon(ii),                           &
             !                M36_col_ind_obs,  M36_row_ind_obs  )
             !           
             !           if ( (nint(M36_col_ind_tile)/=nint(M36_col_ind_obs))  .or.     &
             !                (nint(M36_row_ind_tile)/=nint(M36_row_ind_obs))        )  &
             !                tmp_tile_num(ii) = -9999
             !           
             !        end if
             !        
             !     end do
             !     
             !  end if
             !
             ! --------------------------------------------------------------------------
             
             
             ! compute super-obs for each tile from all obs w/in that tile
             !     (also eliminate observations that are not in domain)
             
             do ii=1,N_obs_kept(kk)
                
                ind_tile = tmp_tile_num(ii)   ! 1<=tmp_tile_num<=N_catf (unless nodata)
                
                if (ind_tile>0) then          ! this step eliminates obs outside domain
                
                   SMAP_data(ind_tile) = SMAP_data(ind_tile) + tmp_tb_1(  ii)
                   SMAP_lon( ind_tile) = SMAP_lon( ind_tile) + tmp_lon(   ii)
                   SMAP_lat( ind_tile) = SMAP_lat( ind_tile) + tmp_lat(   ii)
                   SMAP_time(ind_tile) = SMAP_time(ind_tile) + tmp_time_1(ii)
                   
                   N_obs_in_tile(ind_tile) = N_obs_in_tile(ind_tile) + 1
                   
                end if
             
             end do

             deallocate(tmp_tile_num)
             
          end if
          
          ! clean up
          
          if (allocated(tmp_lon           )) deallocate(tmp_lon           )
          if (allocated(tmp_lat           )) deallocate(tmp_lat           )
          if (allocated(tmp_col           )) deallocate(tmp_col           )
          if (allocated(tmp_row           )) deallocate(tmp_row           )
          if (allocated(tmp_time_1        )) deallocate(tmp_time_1        )
          if (allocated(tmp_time_2        )) deallocate(tmp_time_2        )
          if (allocated(tmp_tb_1          )) deallocate(tmp_tb_1          )
          if (allocated(tmp_tb_2          )) deallocate(tmp_tb_2          )
          if (allocated(tmp_tb_qual_flag_1)) deallocate(tmp_tb_qual_flag_1)
          if (allocated(tmp_tb_qual_flag_2)) deallocate(tmp_tb_qual_flag_2)
          if (allocated(tmp_tb_error_1)) deallocate(tmp_tb_error_1)
          if (allocated(tmp_tb_error_2)) deallocate(tmp_tb_error_2)
          
       end do  ! kk=1,N_fnames
          
       ! normalize
       
       do  ii=1,N_catf
          
          if (N_obs_in_tile(ii)>1) then
             
             tmpreal = real(N_obs_in_tile(ii))
             
             SMAP_data(ii) = SMAP_data(ii)/     tmpreal
             SMAP_lon( ii) = SMAP_lon( ii)/     tmpreal
             SMAP_lat( ii) = SMAP_lat( ii)/     tmpreal
             SMAP_time(ii) = SMAP_time(ii)/real(tmpreal,kind(0.0D0))
             
          elseif (N_obs_in_tile(ii)==0) then
             
             SMAP_data(ii) =      this_obs_param%nodata
             SMAP_lon( ii) =      this_obs_param%nodata
             SMAP_lat( ii) =      this_obs_param%nodata
             SMAP_time(ii) = real(this_obs_param%nodata,kind(0.0D0))
             
          end if
          
       end do
       
       ! --------------------------------
       
       ! set observation error standard deviation
       
       do ii=1,N_catf
          std_SMAP_data(ii) = this_obs_param%errstd
       end do
       
       ! --------------------------------
       
       if (any(N_obs_in_tile>0)) then
          
          found_obs = .true.
          
       else 
          
          found_obs = .false.
          
       end if
       
    end if  ! N_fnames==0
    
    ! -------------------------------------------------
    !
    ! write "obslog" file

    if (write_obslog) then

       YYYYMMDD_HHMMSSz = date_time2string(date_time)

       tmpstr80 = 'read_obs_SMAP_halforbit_Tb()'  ! name of this subroutine
              
       do kk=1,N_fnames
          
          fname_tmp = trim(this_obs_param%path) // fname_list(kk)
          
          write (tmpstr12,'(i12)') N_obs_kept(kk)    ! convert integer to string
          
          call add_to_obslog( YYYYMMDD_HHMMSSz, this_obs_param%descr, tmpstr80, &
               tmpstr12, fname_tmp )
          
       end do

    end if

    ! clean up
    
    if (logit) write (logunit,*) 'read_obs_SMAP_halforbit_Tb(): done.'
    
  end subroutine read_obs_SMAP_halforbit_Tb
  
  ! *****************************************************************

  subroutine turn_off_assim_SMAP_L1CTb(N_obs_param, obs_param, N_obsl, Observations_l)
    
    ! this subroutine turns off the assimilation of *individual* L1C_Tb obs 
    !  if corresponding L2AP_Tb obs are assimilated 
    
    ! rationale: SMAP L1C_Tb obs are used to derive the disaggregated L2AP_Tb obs
    !  and should not be assimilated along with L2AP_Tb
    
    ! L1C_Tb  obs are on the EASEv2 36 km grid ("M36")
    ! L2AP_Tb obs are on the EASEv2  9 km grid ("M09")

    ! reichle, 17 Jan 2014
    ! reichle,  5 May 2015 - added *ascending* L2AP
 
    implicit none
    
    integer,                                      intent(in)    :: N_obs_param, N_obsl
    
    type(obs_param_type), dimension(N_obs_param), intent(in)    :: obs_param  
    
    type(obs_type),       dimension(N_obsl),      intent(inout) :: Observations_l  
        
    ! local variables 

    logical            :: turnoff_L1C_Tbh_A, turnoff_L1C_Tbv_A 
    logical            :: turnoff_L1C_Tbh_D, turnoff_L1C_Tbv_D 

    integer            :: n, ii, j, N_obsf, N_cols, N_rows

    integer            :: species_L1C_Tbh_A, species_L2AP_Tbh_A
    integer            :: species_L1C_Tbh_D, species_L2AP_Tbh_D
    integer            :: species_L1C_Tbv_A, species_L2AP_Tbv_A
    integer            :: species_L1C_Tbv_D, species_L2AP_Tbv_D

    integer            :: ind_L1C_Tbh_A, ind_L2AP_Tbh_A
    integer            :: ind_L1C_Tbh_D, ind_L2AP_Tbh_D
    integer            :: ind_L1C_Tbv_A, ind_L2AP_Tbv_A
    integer            :: ind_L1C_Tbv_D, ind_L2AP_Tbv_D

    real               :: col, row
    
    integer,        dimension(numprocs)              :: N_obsl_vec, tmp_low_ind
    
    type(obs_type), dimension(:),        allocatable :: Observations_f
    
    logical,        dimension(:,:),      allocatable :: mask_h_A, mask_v_A
    logical,        dimension(:,:),      allocatable :: mask_h_D, mask_v_D

    character(len=*), parameter :: Iam = 'turn_off_assim_SMAP_L1CTb'

    ! ------------------------------------------------------------------------------    
    
    ! determine species and index numbers of conflicting obs species
    
    species_L1C_Tbh_A  = -9999
    species_L1C_Tbh_D  = -9999
    species_L1C_Tbv_A  = -9999
    species_L1C_Tbv_D  = -9999
    species_L2AP_Tbh_A = -9999
    species_L2AP_Tbh_D = -9999
    species_L2AP_Tbv_A = -9999
    species_L2AP_Tbv_D = -9999

    ind_L1C_Tbh_A      = -9999
    ind_L1C_Tbh_D      = -9999
    ind_L1C_Tbv_A      = -9999
    ind_L1C_Tbv_D      = -9999
    ind_L2AP_Tbh_A     = -9999
    ind_L2AP_Tbh_D     = -9999
    ind_L2AP_Tbv_A     = -9999
    ind_L2AP_Tbv_D     = -9999
    
    do j=1,N_obs_param

       ! reichle, 1 Feb 2018: Only worry about assimilated species.
       !                      NOTE: At most one of L1C_Tb, L1C_Tb E09, or L1C_Tb E27 can be 
       !                            assimilated at a time, checked in read_ens_upd_inputs().

       if (obs_param(j)%assim) then     
          
          select case (trim(obs_param(j)%descr))
             
          case('SMAP_L1C_Tbh_A','SMAP_L1C_Tbh_E09_A','SMAP_L1C_Tbh_E27_A'); species_L1C_Tbh_A =obs_param(j)%species; ind_L1C_Tbh_A =j 
          case('SMAP_L1C_Tbh_D','SMAP_L1C_Tbh_E09_D','SMAP_L1C_Tbh_E27_D'); species_L1C_Tbh_D =obs_param(j)%species; ind_L1C_Tbh_D =j 
          case('SMAP_L1C_Tbv_A','SMAP_L1C_Tbv_E09_A','SMAP_L1C_Tbv_E27_A'); species_L1C_Tbv_A =obs_param(j)%species; ind_L1C_Tbv_A =j 
          case('SMAP_L1C_Tbv_D','SMAP_L1C_Tbv_E09_D','SMAP_L1C_Tbv_E27_D'); species_L1C_Tbv_D =obs_param(j)%species; ind_L1C_Tbv_D =j 
          case('SMAP_L2AP_Tbh_A');                                          species_L2AP_Tbh_A=obs_param(j)%species; ind_L2AP_Tbh_A=j 
          case('SMAP_L2AP_Tbh_D');                                          species_L2AP_Tbh_D=obs_param(j)%species; ind_L2AP_Tbh_D=j 
          case('SMAP_L2AP_Tbv_A');                                          species_L2AP_Tbv_A=obs_param(j)%species; ind_L2AP_Tbv_A=j 
          case('SMAP_L2AP_Tbv_D');                                          species_L2AP_Tbv_D=obs_param(j)%species; ind_L2AP_Tbv_D=j 

          end select
          
       end if

    end do
    
    ! determine whether there is possibly a redundancy

    turnoff_L1C_Tbh_A = .false.
    turnoff_L1C_Tbh_D = .false.
    turnoff_L1C_Tbv_A = .false.
    turnoff_L1C_Tbv_D = .false.
    
    if (ind_L1C_Tbh_A>0 .and. ind_L2AP_Tbh_A>0) turnoff_L1C_Tbh_A = .true.
    if (ind_L1C_Tbh_D>0 .and. ind_L2AP_Tbh_D>0) turnoff_L1C_Tbh_D = .true.
    if (ind_L1C_Tbv_A>0 .and. ind_L2AP_Tbv_A>0) turnoff_L1C_Tbv_A = .true.
    if (ind_L1C_Tbv_D>0 .and. ind_L2AP_Tbv_D>0) turnoff_L1C_Tbv_D = .true.

    ! -----------------------------------------------------------------------

    ! proceed only if there is work to be done
    
    if ( turnoff_L1C_Tbh_A .or. turnoff_L1C_Tbv_A .or.                &
         turnoff_L1C_Tbh_D .or. turnoff_L1C_Tbv_D        ) then
       
       ! gather local obs 
       
#ifdef LDAS_MPI
       
       call MPI_Gather(                 &
            N_obsl,     1, MPI_integer, &
            N_obsl_vec, 1, MPI_integer, & 
            0, mpicomm, mpierr ) 
       
#else
       
       N_obsl_vec(1) = N_obsl
       
#endif
       
       if (root_proc) then
          
          N_obsf = sum(N_obsl_vec)
          
          allocate(Observations_f(N_obsf))
          
          tmp_low_ind(1) = 1
          
          do n=1,numprocs-1
             
             tmp_low_ind(n+1) = tmp_low_ind(n) + N_obsl_vec(n)
             
          end do
          
       end if
       
#ifdef LDAS_MPI
       
       call MPI_GATHERV(                                                    &
            Observations_l,  N_obsl,                      MPI_obs_type,     &
            Observations_f,  N_obsl_vec,  tmp_low_ind-1,  MPI_obs_type,     &
            0, mpicomm, mpierr ) 
       
#else             
       
       Observations_f = Observations_l
       
#endif
       
       ! ---------------------------------------------------------    
       !
       ! assemble 36 km EASEv2 mask of L2AP_Tb obs 

       call MAPL_ease_extent( 'EASEv2_M36', N_cols, N_rows )
       
       allocate( mask_h_A(N_cols,N_rows) )
       allocate( mask_h_D(N_cols,N_rows) )
       allocate( mask_v_A(N_cols,N_rows) )
       allocate( mask_v_D(N_cols,N_rows) )
       
       mask_h_A = .false.   ! initialize
       mask_h_D = .false.   ! initialize
       mask_v_A = .false.   ! initialize
       mask_v_D = .false.   ! initialize
    
       if (root_proc) then
          
          ! mask for H-pol ascending
          
          if (turnoff_L1C_Tbh_A) then
             
             do ii=1,N_obsf
                
                if  (Observations_f(ii)%species==species_L2AP_Tbh_A) then  
                   
                   call MAPL_ease_convert('EASEv2_M36', Observations_f(ii)%lat, Observations_f(ii)%lon, &
                        col, row)

                   ! set mask=.true. for the M36 grid cell that contains the L2AP_Tb obs;
                   ! note conversion to one-based indices
                   
                   mask_h_A(nint(col)+1,nint(row)+1) = .true.
                   
                end if
                
             end do

          end if

          ! mask for H-pol descending
          
          if (turnoff_L1C_Tbh_D) then
             
             do ii=1,N_obsf
                
                if  (Observations_f(ii)%species==species_L2AP_Tbh_D) then  
                   
                   call MAPL_ease_convert('EASEv2_M36', Observations_f(ii)%lat, Observations_f(ii)%lon, &
                        col, row)

                   ! set mask=.true. for the M36 grid cell that contains the L2AP_Tb obs;
                   ! note conversion to one-based indices
                   
                   mask_h_D(nint(col)+1,nint(row)+1) = .true.
                   
                end if
                
             end do

          end if
          
          ! mask for V-pol ascending
          
          if (turnoff_L1C_Tbv_A) then
             
             do ii=1,N_obsf
                
                if  (Observations_f(ii)%species==species_L2AP_Tbv_A) then  
                   
                   call MAPL_ease_convert('EASEv2_M36', Observations_f(ii)%lat, Observations_f(ii)%lon, &
                        col, row)

                   ! set mask=.true. for the M36 grid cell that contains the L2AP_Tb obs;
                   ! note conversion to one-based indices
                   
                   mask_v_A(nint(col)+1,nint(row)+1) = .true.
                   
                end if
                
             end do
             
          end if

          ! mask for V-pol descending
          
          if (turnoff_L1C_Tbv_D) then
             
             do ii=1,N_obsf
                
                if  (Observations_f(ii)%species==species_L2AP_Tbv_D) then  
                   
                   call MAPL_ease_convert('EASEv2_M36', Observations_f(ii)%lat, Observations_f(ii)%lon, &
                        col, row)

                   ! set mask=.true. for the M36 grid cell that contains the L2AP_Tb obs;
                   ! note conversion to one-based indices
                   
                   mask_v_D(nint(col)+1,nint(row)+1) = .true.
                   
                end if
                
             end do
             
          end if

          deallocate(Observations_f)
          
       end if  ! (root_proc)
       
       ! MPI broadcast masks
       
       call MPI_Bcast(mask_h_A, N_cols*N_rows, MPI_LOGICAL, 0, mpicomm, mpierr)
       call MPI_Bcast(mask_h_D, N_cols*N_rows, MPI_LOGICAL, 0, mpicomm, mpierr)
       call MPI_Bcast(mask_v_A, N_cols*N_rows, MPI_LOGICAL, 0, mpicomm, mpierr)
       call MPI_Bcast(mask_v_D, N_cols*N_rows, MPI_LOGICAL, 0, mpicomm, mpierr)
       
       ! ---------------------------------------------------------    
       !
       ! apply H-pol masks
       
       if (turnoff_L1C_Tbh_A) then
          
          do ii=1,N_obsl
             
             if (Observations_l(ii)%species==species_L1C_Tbh_A) then  
                
                call MAPL_ease_convert('EASEv2_M36',                                      &
                     Observations_l(ii)%lat, Observations_l(ii)%lon, col, row)
                
                ! note conversion to one-based indices
                
                if (mask_h_A(nint(col)+1,nint(row)+1))  Observations_l(ii)%assim = .false.

             end if

          end do

       end if

       if (turnoff_L1C_Tbh_D) then
          
          do ii=1,N_obsl
             
             if (Observations_l(ii)%species==species_L1C_Tbh_D) then  
                
                call MAPL_ease_convert('EASEv2_M36',                                      &
                     Observations_l(ii)%lat, Observations_l(ii)%lon, col, row)
                
                ! note conversion to one-based indices
                
                if (mask_h_D(nint(col)+1,nint(row)+1))  Observations_l(ii)%assim = .false.

             end if

          end do

       end if
       
       ! apply V-pol masks
       
       if (turnoff_L1C_Tbv_A) then
          
          do ii=1,N_obsl
             
             if (Observations_l(ii)%species==species_L1C_Tbv_A) then  
                
                call MAPL_ease_convert('EASEv2_M36',                                      &
                     Observations_l(ii)%lat, Observations_l(ii)%lon, col, row)
                
                ! note conversion to one-based indices
                
                if (mask_v_A(nint(col)+1,nint(row)+1))  Observations_l(ii)%assim = .false.

             end if
       
          end do
          
       end if
       
       if (turnoff_L1C_Tbv_D) then
          
          do ii=1,N_obsl
             
             if (Observations_l(ii)%species==species_L1C_Tbv_D) then  
                
                call MAPL_ease_convert('EASEv2_M36',                                      &
                     Observations_l(ii)%lat, Observations_l(ii)%lon, col, row)
                
                ! note conversion to one-based indices
                
                if (mask_v_D(nint(col)+1,nint(row)+1))  Observations_l(ii)%assim = .false.

             end if
       
          end do
          
       end if
       
       ! clean up
       
       deallocate( mask_h_A )
       deallocate( mask_h_D )
       deallocate( mask_v_A )
       deallocate( mask_v_D )
       
    end if  ! (turnoff_L1C_Tbh_A .or. turnoff_L1C_Tbv_A .or. turnoff_L1C_Tbh_D .or. turnoff_L1C_Tbv_D)
    
  end subroutine turn_off_assim_SMAP_L1CTb
  
  ! *****************************************************************
  
  subroutine read_obs_fnames( date_time, this_obs_param,         &
       fname_of_fname_list, N_max, N_fnames, fname_list,         &
       obs_dir_hier )
    
    ! read the file within an obs Yyyyy/Mmm/Ddd directory that lists
    !   the obs file names, preface file names with "Yyyyy/Mmm/Ddd",
    !   and return in "fname_list"
    !
    ! optional input argument: 
    !   obs_dir_hier==1 : preface file names with "Yyyyy/Mmm" instead 
    !
    ! this subroutine is needed when obs file names cannot be predicted
    !   and must be provided in a short text file that lists the file names
    !   (e.g., SMAP Tb or soil moisture h5 files, ASCAT soil moisture BUFR files)
    !
    ! reichle,  3 Jan 2014
    ! reichle,  8 Jun 2017: Use "%flistpath" and "%flistname" from "obs_param_type". 
    ! A M Fox, reichle, 22 Sep 2023: added optional argument obs_dir_hier
    !
    ! ---------------------------------------------------------------------------------
    
    implicit none
    
    type(date_time_type),             intent(in)  :: date_time
    
    type(obs_param_type),             intent(in)  :: this_obs_param
    
    character( *),                    intent(in)  :: fname_of_fname_list

    integer,                          intent(in)  :: N_max

    integer,                          intent(out) :: N_fnames

    character(200), dimension(N_max), intent(out) :: fname_list
    
    integer, optional,                intent(in)  :: obs_dir_hier
    
    ! local variables
    
    character(300)       :: fname
    character(200)       :: fpath_tmp
    character( 80)       :: fname_tmp
    character(200)       :: tmpstr200

    character( 14)       :: YYYYMMDDdir
    character( 10)       :: YYYYMMdir
    character(  4)       :: YYYY
    character(  2)       :: MM, DD

    integer              :: ii, istat

    character(len=*), parameter :: Iam = 'read_obs_fnames'
    character(len=400) :: err_msg

    ! ---------------------------------------------------------------------
    
    write (YYYY,'(i4.4)') date_time%year
    write (MM  ,'(i2.2)') date_time%month
    write (DD  ,'(i2.2)') date_time%day
    
    YYYYMMDDdir = 'Y' // YYYY // '/M' // MM // '/D' // DD // '/'
    YYYYMMdir =   'Y' // YYYY // '/M' // MM // '/'

    ! initialize default values

    fpath_tmp = this_obs_param%path
    fname_tmp = fname_of_fname_list

    ! use inputs from ensupd nml file if not empty 

    if (len_trim(this_obs_param%flistpath)>0)  fpath_tmp = this_obs_param%flistpath
    if (len_trim(this_obs_param%flistname)>0)  fname_tmp = this_obs_param%flistname
    
    fname = trim(fpath_tmp) // '/' // YYYYMMDDdir // trim(fname_tmp)
    
    open( 10, file=fname, form='formatted', action='read', iostat=istat)
   
    if (istat/=0) then
       err_msg = 'cannot open file ' // trim(fname)
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if
        
    if (logit) write(logunit,'(400A)') 'reading file ' // trim(fname)
    
    ! read list of file names

    istat = 0
    ii    = 0
    
    do while (istat==0)
       
       read(10, '(A)',iostat=istat) tmpstr200
       
       if (istat==0) then
          
          ii = ii+1

          if (ii>N_max) then
             err_msg = 'too many files in list'
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          end if

          ! preface file names with "Yyyyy/Mmm/Ddd" (default)
          
          fname_list(ii) = YYYYMMDDdir // trim(tmpstr200)
          
          if (present(obs_dir_hier)) then
             
             if (obs_dir_hier == 1) then
                
                ! preface file names with "Yyyyy/Mmm"
                
                fname_list(ii) = YYYYMMdir // trim(tmpstr200)
                
             else
                
                err_msg = 'Unrecognized value of optional argument obs_dir_hier'
                call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
                
             end if
          end if
          
       else
          
          exit
          
       end if
       
    end do
    
    close(10, status='keep')

    N_fnames = ii

  end subroutine read_obs_fnames

  ! *****************************************************************

  type(date_time_type) function SMAPdatetime_to_DateTimeType( SMAP_date_time )
    
    ! convert SMAP date/time strings to LDASsa date_time_type

    ! reichle,  6 Jan 2014
    
    implicit none
    
    ! input arguments
    
    character(len=*) :: SMAP_date_time
    
    ! local variables
    
    type(date_time_type) :: date_time
        
    character(4) :: YYYY
    character(2) :: MM, DD, HH, MI, SS

    integer      :: YYYY_is, YYYY_ie
    integer      :: MM_is,   MM_ie
    integer      :: DD_is,   DD_ie
    integer      :: HH_is,   HH_ie
    integer      :: MI_is,   MI_ie
    integer      :: SS_is,   SS_ie
    
    character(len=*), parameter :: Iam = 'SMAPdatetime_to_DateTimeType'
    character(len=400) :: err_msg

    ! ---------------------------------------------------
    
    if ( (len_trim(SMAP_date_time)==15) .and.            &
         (SMAP_date_time( 9: 9)=='T')          ) then
       
       ! format: "20010727T160914"  (yyyymmddThhmmss)

       YYYY_is =  1;       YYYY_ie =  4;
       MM_is   =  5;       MM_ie   =  6;
       DD_is   =  7;       DD_ie   =  8;
       HH_is   = 10;       HH_ie   = 11;
       MI_is   = 12;       MI_ie   = 13;
       SS_is   = 14;       SS_ie   = 15;
       
    else if (                                            &
         (len_trim(SMAP_date_time)==24) .and.            &
         (SMAP_date_time( 5: 5)=='-')   .and.            &
         (SMAP_date_time( 8: 8)=='-')   .and.            &
         (SMAP_date_time(11:11)=='T')   .and.            &
         (SMAP_date_time(14:14)==':')   .and.            &
         (SMAP_date_time(17:17)==':')   .and.            &
         (SMAP_date_time(20:20)=='.')   .and.            &
         (SMAP_date_time(24:24)=='Z')          ) then
       
       ! format: "2001-07-27T16:09:14.567Z"
       
       YYYY_is =  1;       YYYY_ie =  4;
       MM_is   =  6;       MM_ie   =  7;
       DD_is   =  9;       DD_ie   = 10;
       HH_is   = 12;       HH_ie   = 13;
       MI_is   = 15;       MI_ie   = 16;
       SS_is   = 18;       SS_ie   = 19;
       
    else       

       err_msg = 'invalid SMAPdatetime string'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          
    end if
    
    YYYY = SMAP_date_time(YYYY_is:YYYY_ie)
    MM   = SMAP_date_time(MM_is  :MM_ie  )
    DD   = SMAP_date_time(DD_is  :DD_ie  )
    HH   = SMAP_date_time(HH_is  :HH_ie  )
    MI   = SMAP_date_time(MI_is  :MI_ie  )
    SS   = SMAP_date_time(SS_is  :SS_ie  )
    
    read (YYYY,*) date_time%year
    read (MM  ,*) date_time%month
    read (DD  ,*) date_time%day
    read (HH  ,*) date_time%hour
    read (MI  ,*) date_time%min
    read (SS  ,*) date_time%sec
    
    call get_dofyr_pentad( date_time )

    SMAPdatetime_to_DateTimeType = date_time
    
  end function SMAPdatetime_to_DateTimeType
    
  ! *****************************************************************
  
  subroutine read_obs(                                               &
       work_path, exp_id,                                            &
       date_time, dtstep_assim, N_catf, tile_coord_f,                &
       obs2tile_grid_f, tile_grid_g_ESMF,                            &
       N_tile_in_cell_ij, tile_num_in_cell_ij,                       &
       this_obs_param, write_obslog,                                 &
       found_obs, scaled_obs,                                        &
       tmp_obs, tmp_std_obs, tmp_lon, tmp_lat, tmp_time, tmp_assim )
    
    ! read observations and optionally scale observations to model clim
    !
    ! intended to be called by root_proc

    ! 10 Jun 2011 - removed model-based QC for MPI re-structuring (now done
    !               in connection with get_obs_pred())
    ! 22 Nov 2011 - minor clean-up, renamed scale_obs_*() subroutines
    ! 23 Aug 2013 - added possibility of using lat/lon of obs from reader  
    !                (rather than using lat/lon from model tile_coord_f)
    ! 31 Jan 2014 - added output of time stamp ("tmp_time")
    ! 14 Jul 2014 - added summary diagnostic "scaled_obs" 
    !                (indicates whether any of the founds obs were scaled)
    !  6 Jun 2016 - added functionality to keep obs that cannot be scaled
    !                (but will not be assimilated; SMAP/SMOS Tb only for now)
    !  9 Nov 2026 - added input tile_grid_g_ESMF (ESMF grid associated with cube-sphere tile space) (amfox)

    implicit none

    ! inputs:
    
    character(*),          intent(in) :: work_path
    character(*),          intent(in) :: exp_id

    type(date_time_type),  intent(in) :: date_time
    
    integer,               intent(in) :: dtstep_assim, N_catf
    
    type(tile_coord_type), dimension(:), pointer :: tile_coord_f  ! input
    
    type(grid_def_type),   intent(in) :: obs2tile_grid_f

    type(ESMF_Grid),       intent(in) :: tile_grid_g_ESMF   ! needed for obs-to-tile mapping in cube-sphere tile space
    
    integer, dimension(obs2tile_grid_f%N_lon,obs2tile_grid_f%N_lat), intent(in) :: &
         N_tile_in_cell_ij
    
    integer, dimension(:,:,:), pointer :: tile_num_in_cell_ij   ! input
    
    type(obs_param_type),  intent(in) :: this_obs_param

    logical,               intent(in) :: write_obslog

    ! outputs:

    real,    intent(out), dimension(N_catf) :: tmp_obs
    real,    intent(out), dimension(N_catf) :: tmp_std_obs
    real,    intent(out), dimension(N_catf) :: tmp_lon
    real,    intent(out), dimension(N_catf) :: tmp_lat
    real*8,  intent(out), dimension(N_catf) :: tmp_time
    logical, intent(out), dimension(N_catf) :: tmp_assim

    logical, intent(out)                    :: found_obs, scaled_obs

    ! obs time stamp in LDASsa *must* be in J2000 seconds with 'TT12' epoch
    ! (see enkf_types.F90)

    character(4),     parameter :: J2000_epoch_id = 'TT12'  ! see date_time_util.F90

    character(len=*), parameter :: Iam = 'read_obs'
    character(len=400) :: err_msg

    ! -------------------------------------------------------------

    scaled_obs = .false.  ! initialize

    tmp_assim  = .true.   ! initialize

    ! initialize lat/lon/time info (may later be overwritten by individual reader)
    
    tmp_lon  = tile_coord_f%com_lon
    tmp_lat  = tile_coord_f%com_lat

    ! obs time stamp in LDASsa *must* be in J2000 seconds with 'TT12' epoch
    ! (see enkf_types.F90)
    ! if needed, must be converted by obs reader (e.g., ASCAT/EUMETSAT)

    tmp_time = datetime_to_J2000seconds(date_time, J2000_epoch_id )
    
    ! -----------------------------
    
    ! choose appropriate reader
    
    select case (trim(this_obs_param%descr))
  
    case ('ae_l2_sm_a', 'ae_l2_sm_d')
       
       call read_obs_ae_l2_sm(                                        &
            work_path, exp_id,                                        &
            date_time, dtstep_assim, N_catf, tile_coord_f,            &
            obs2tile_grid_f, tile_grid_g_ESMF,                        &
            N_tile_in_cell_ij, tile_num_in_cell_ij,                   &
            this_obs_param,                                           &
            found_obs, tmp_obs, tmp_std_obs )
       
       ! scale observations to model climatology
       
       if (this_obs_param%scale .and. found_obs) then

          scaled_obs = .true.
          
          call scale_obs_sfmc_cdf( N_catf, tile_coord_f, this_obs_param,   &
               tmp_obs, tmp_std_obs )
          
       end if

       
    case ('ae_sm_LPRM_a_C', 'ae_sm_LPRM_d_C', 'ae_sm_LPRM_a_X', 'ae_sm_LPRM_d_X' )
       
       call read_obs_ae_sm_LPRM(                                      &
            work_path, exp_id,                                        &
            date_time, dtstep_assim, N_catf, tile_coord_f,            &
            obs2tile_grid_f, tile_grid_g_ESMF,                        &
            N_tile_in_cell_ij, tile_num_in_cell_ij,                   &
            this_obs_param,                                           &
            found_obs, tmp_obs, tmp_std_obs )
       
       ! scale observations to model climatology
       
       if (this_obs_param%scale .and. found_obs) then
          
          scaled_obs = .true.
          
          call scale_obs_sfmc_cdf( N_catf, tile_coord_f, this_obs_param,   &
               tmp_obs, tmp_std_obs )

       end if

       
    case ('ASCAT_SM_A', 'ASCAT_SM_D' )
       
       call read_obs_sm_ASCAT(                                        &
            work_path, exp_id,                                        &
            date_time, dtstep_assim, N_catf, tile_coord_f,            &
            obs2tile_grid_f, tile_grid_g_ESMF,                        &
            N_tile_in_cell_ij, tile_num_in_cell_ij,                   &
            this_obs_param,                                           &
            found_obs, tmp_obs, tmp_std_obs )
       
       ! scale observations to model climatology
       
       if (this_obs_param%scale .and. found_obs) then
          
          scaled_obs = .true.
          
          call scale_obs_sfmc_cdf( N_catf, tile_coord_f, this_obs_param,   &
               tmp_obs, tmp_std_obs )
          
       end if
       
    case ('ASCAT_META_SM','ASCAT_METB_SM','ASCAT_METC_SM' )

       call read_obs_sm_ASCAT_EUMET(                                  &
            date_time, dtstep_assim, N_catf, tile_coord_f,            &
            obs2tile_grid_f, tile_grid_g_ESMF,                        &
            N_tile_in_cell_ij, tile_num_in_cell_ij,                   &
            this_obs_param,                                           &
            found_obs, tmp_obs, tmp_std_obs, tmp_lon, tmp_lat,        &
            tmp_time )

       ! scale observations to model climatology

       if (this_obs_param%scale .and. found_obs) then

          scaled_obs = .true.

          call scale_obs_sfmc_zscore( N_catf, tile_coord_f,           &
               date_time, this_obs_param, tmp_lon, tmp_lat, tmp_time, &
               tmp_obs, tmp_std_obs )

       end if

    case ('ASCAT_HSAF_META_SM','ASCAT_HSAF_METB_SM','ASCAT_HSAF_METC_SM' )

       call read_obs_sm_ASCAT_HSAF(                                   &
            date_time, dtstep_assim, N_catf, tile_coord_f,            &
            obs2tile_grid_f, tile_grid_g_ESMF,                        &
            N_tile_in_cell_ij, tile_num_in_cell_ij,                   &
            this_obs_param, write_obslog,                             &
            found_obs, tmp_obs, tmp_std_obs, tmp_lon, tmp_lat,        &
            tmp_time )

       ! scale observations to model climatology

       if (this_obs_param%scale .and. found_obs) then

          scaled_obs = .true.

          call scale_obs_sfmc_zscore( N_catf, tile_coord_f,           &
               date_time, this_obs_param, tmp_lon, tmp_lat, tmp_time, &
               tmp_obs, tmp_std_obs )

       end if
       
    case ('CYGNSS_SM_6hr','CYGNSS_SM_daily')
       
       call read_obs_sm_CYGNSS(                                       &
            date_time, dtstep_assim, N_catf, tile_coord_f,            &
            obs2tile_grid_f, tile_grid_g_ESMF,                        &
            N_tile_in_cell_ij, tile_num_in_cell_ij,                   &
            this_obs_param, write_obslog,                             &
            found_obs, tmp_obs, tmp_std_obs, tmp_lon, tmp_lat,        &
            tmp_time )
       
       ! scale observations to model climatology
       
       if (this_obs_param%scale .and. found_obs) then
          
          scaled_obs = .true.
          
          call scale_obs_sfmc_zscore( N_catf, tile_coord_f,           &
               date_time, this_obs_param, tmp_lon, tmp_lat, tmp_time, &
               tmp_obs, tmp_std_obs )
          
       end if

    case ('CYGNSS_L1_DDM3X5_CROP_SCALAR')

       call read_obs_cygnss_l1_scalar(                                &
            date_time, dtstep_assim, N_catf, tile_coord_f,            &
            obs2tile_grid_f,                                          &
            this_obs_param,                                           &
            found_obs, tmp_obs, tmp_std_obs, tmp_lon, tmp_lat,        &
            tmp_time)

       ! scale observations to model climatology

       if (this_obs_param%scale .and. found_obs) then

          scaled_obs = .true.

          call scale_obs_cygl1scal_zscore( N_catf, tile_coord_f,      &
               obs2tile_grid_f, date_time, this_obs_param,            &
               tmp_obs, tmp_std_obs )

       end if
       
    case ('isccp_tskin_gswp2_v1')
       
       call read_obs_isccp_tskin_gswp2_v1(                            &
            date_time, N_catf, tile_coord_f,                          &
            obs2tile_grid_f, tile_grid_g_ESMF,                        &
            N_tile_in_cell_ij, tile_num_in_cell_ij,                   &
            this_obs_param,                                           &
            found_obs, tmp_obs, tmp_std_obs )
       
       if (this_obs_param%scale .and. found_obs) then
          
          scaled_obs = .true.
          
          call scale_obs_tskin_zscore( N_catf, tile_coord_f,          &
               date_time, this_obs_param,  tmp_obs, tmp_std_obs )
          
       end if
       
    case ('isccp_tskin_ceop3n4')
              
       call read_obs_isccp_tskin_ceop3n4(                             &
            date_time, N_catf, tile_coord_f,                          &
            this_obs_param,                                           &
            found_obs, tmp_obs, tmp_std_obs )
       
       if (this_obs_param%scale .and. found_obs) then
          
          scaled_obs = .true.

          call scale_obs_tskin_zscore( N_catf, tile_coord_f,          &
               date_time, this_obs_param,  tmp_obs, tmp_std_obs )
       
       end if
       
    case ('isccp_tskin_ceop3n4_hdASC')
       
       call read_obs_isccp_ts_ceop3n4_hdASC(                          &
            date_time, N_catf, tile_coord_f,                          &
            this_obs_param,                                           &
            found_obs, tmp_obs, tmp_std_obs )
       
       if (this_obs_param%scale .and. found_obs) then
          
          scaled_obs = .true.
          
          call scale_obs_tskin_zscore( N_catf, tile_coord_f,          &
               date_time, this_obs_param,  tmp_obs, tmp_std_obs )

       end if
       
    case ('RedArkOSSE_sm')
       
       call read_obs_RedArkOSSE_sm(                                   &
            date_time, N_catf, tile_coord_f, this_obs_param,          &
            found_obs, tmp_obs, tmp_std_obs )
       
       ! scale observations to model climatology (use AMSR-E subroutine)
       
       if (this_obs_param%scale .and. found_obs) then
          
          scaled_obs = .true.
          
          call scale_obs_sfmc_cdf( N_catf, tile_coord_f, this_obs_param,   &
               tmp_obs, tmp_std_obs )

       end if
       
    case ('RedArkOSSE_CLSMsynthSM')
       
       call read_obs_RedArkOSSE_CLSMsynthSM(                          &
            date_time, N_catf, this_obs_param,                        &
            found_obs, tmp_obs, tmp_std_obs )
       
       ! scale observations to model climatology (use AMSR-E subroutine)
       
       if (this_obs_param%scale .and. found_obs) then
          
          scaled_obs = .true.
          
          call scale_obs_sfmc_cdf( N_catf, tile_coord_f, this_obs_param,   &
               tmp_obs, tmp_std_obs )

       end if
       
    case ('RedArkOSSE_truth_50mm','RedArkOSSE_truth_400mm')
       
       call read_obs_RedArkOSSE_truth(                                   &
            date_time, N_catf, this_obs_param,                           &
            found_obs, tmp_obs, tmp_std_obs )

       ! scale observations to model climatology (use AMSR-E subroutine)
       
       if (this_obs_param%scale .and. found_obs) then
      
          scaled_obs = .true.
          
          call scale_obs_sfmc_cdf( N_catf, tile_coord_f, this_obs_param,   &
               tmp_obs, tmp_std_obs )

       end if

       ! assimilation NOT implemented for RedArkOSSE_truth obs
       
       if (this_obs_param%assim) then
          err_msg = 'assimilation NOT implemented for RedArkOSSE_truth obs'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       end if
       
       
    case ('VivianaOK_CLSMsynthSM')
       
       call read_obs_VivianaOK_CLSMsynthSM(                           &
            date_time, N_catf, this_obs_param,                        &
            found_obs, tmp_obs, tmp_std_obs )
       
       ! scale observations to model climatology (use AMSR-E subroutine)
       
       if (this_obs_param%scale .and. found_obs) then
          
          scaled_obs = .true.
          
          call scale_obs_sfmc_cdf( N_catf, tile_coord_f, this_obs_param,   &
               tmp_obs, tmp_std_obs )
          
       end if

    case('SMOS_SM_A','SMOS_SM_D')
       
       call read_obs_SMOS(                                                  &
            date_time, N_catf, this_obs_param,                              &
            dtstep_assim, tile_coord_f, obs2tile_grid_f, tile_grid_g_ESMF,  &
            N_tile_in_cell_ij, tile_num_in_cell_ij, write_obslog,           &
            found_obs, tmp_obs, tmp_std_obs, tmp_lon, tmp_lat )
       
       ! scale observations to model climatology
       
       if (this_obs_param%scale .and. found_obs) then

          scaled_obs = .true.

          call scale_obs_sfmc_cdf( N_catf, tile_coord_f, this_obs_param,   &
               tmp_obs, tmp_std_obs )
          
       end if

    case('SMOS_reg_Tbh_A','SMOS_reg_Tbh_D','SMOS_reg_Tbv_A','SMOS_reg_Tbv_D', &
         'SMOS_fit_Tbh_A','SMOS_fit_Tbh_D','SMOS_fit_Tbv_A','SMOS_fit_Tbv_D')
       
       call read_obs_SMOS(                                                  &
            date_time, N_catf, this_obs_param,                              &
            dtstep_assim, tile_coord_f, obs2tile_grid_f, tile_grid_g_ESMF,  &
            N_tile_in_cell_ij, tile_num_in_cell_ij, write_obslog,           &
            found_obs, tmp_obs, tmp_std_obs, tmp_lon, tmp_lat )
       
       ! scale observations to model climatology
       
       if (this_obs_param%scale .and. found_obs) then

          scaled_obs = .true.

          call scale_obs_Tb_zscore( N_catf, tile_coord_f, date_time,  &
               this_obs_param, tmp_obs, tmp_std_obs, tmp_assim )
          
       end if
       
    case ('MOD10C1','MYD10C1','VNP10C1','VJ110C1','VJ210C1')
       
       call read_obs_MODIS_VIIRS_SCF(                                 &
            date_time, dtstep_assim, N_catf, tile_coord_f,            &
            obs2tile_grid_f, tile_grid_g_ESMF,                        &
            N_tile_in_cell_ij, tile_num_in_cell_ij,                   &
            this_obs_param, write_obslog,                             &
            found_obs, tmp_obs, tmp_std_obs, tmp_lon, tmp_lat )
   
    case('SMAP_L1C_Tbh_A',     'SMAP_L1C_Tbv_A',        &
         'SMAP_L1C_Tbh_D',     'SMAP_L1C_Tbv_D',        &
         'SMAP_L1C_Tbh_E09_A', 'SMAP_L1C_Tbv_E09_A',    &
         'SMAP_L1C_Tbh_E09_D', 'SMAP_L1C_Tbv_E09_D',    &
         'SMAP_L1C_Tbh_E27_A', 'SMAP_L1C_Tbv_E27_A',    &
         'SMAP_L1C_Tbh_E27_D', 'SMAP_L1C_Tbv_E27_D',    &
         'SMAP_L2AP_Tbh_A',    'SMAP_L2AP_Tbv_A',       &
         'SMAP_L2AP_Tbh_D',    'SMAP_L2AP_Tbv_D' )

       call read_obs_SMAP_halforbit_Tb(                                     &
            date_time, N_catf, this_obs_param,                              &
            dtstep_assim, tile_coord_f, obs2tile_grid_f, tile_grid_g_ESMF,  &
            N_tile_in_cell_ij, tile_num_in_cell_ij, write_obslog,           &
            found_obs, tmp_obs, tmp_std_obs, tmp_lon, tmp_lat, tmp_time )
       
       ! scale observations to model climatology
       
       if (this_obs_param%scale .and. found_obs) then

          scaled_obs = .true.
          
          call scale_obs_Tb_zscore( N_catf, tile_coord_f, date_time,  &
               this_obs_param, tmp_obs, tmp_std_obs, tmp_assim )

       end if
      
    case('LaRC_tskin-GOESW', 'LaRC_tskin-GOESE', 'LaRC_tskin-MET09',  & 
         'LaRC_tskin-FY2E-', 'LaRC_tskin-MTST2')
              
       call read_obs_LaRC_Tskin(                                      &
            date_time, dtstep_assim, N_catf, tile_coord_f,            &
            obs2tile_grid_f, tile_grid_g_ESMF,                        &
            N_tile_in_cell_ij, tile_num_in_cell_ij,                   &
            this_obs_param,                                           &
            found_obs, tmp_obs, tmp_std_obs )

       ! NOT IMPLEMENTED: scale observations to model climatology

    case default
       
       err_msg = 'unknown obs_param%descr'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       
    end select
    
    
  end subroutine read_obs
  
    
  ! *****************************************************************
  
  subroutine scale_obs_sfmc_cdf( N_catf, tile_coord_f, this_obs_param,  &
       tmp_obs, tmp_std_obs )
    
    ! scale sfmc obs to model climatology via cdf matching
    ! 
    ! use matlab functions "get_cdf_match_AMSR.m" and "get_model_and_obs_stats.m" 
    ! to create input scaling files
    !
    ! IMPORTANT: Make sure that model and obs data are in the SAME UNITS prior
    !            to generating the input scaling files with the matlab routines.  
    !            Otherwise, the (linear) rescaling outside of the observed 
    !            range (between obs_min and obs_max) will fail!  For example,
    !            ASCAT soil moisture retrievals must first be converted into 
    !            volumetric units that range roughly from 0 to 0.5 m3/m3 
    !            (for some porosity) before they can be rescaled to the 
    !            Catchment model's sfmc (which is in m3/m3).
    
    ! THIS SUBROUTINE COULD USE WORK...
    ! - map from scaling parameter domain to model domain
    ! reichle, 14 Oct 2005
    ! reichle, 26 Sep 2006
    !
    ! bug fix: scaling via linear interpolation outside of [obs_min,obs_max]
    ! reichle, 27 Jan 2006    
    !
    ! reichle, 22 Nov 2011 - renamed subroutine, minor clean-up, added comments
    ! reichle,  9 Nov 2012 - edited to enable use of stats file that do not 
    !                         perfectly match current domain (as in tile_coord_f)
    
    implicit none
    
    integer, intent(in) :: N_catf
        
    type(tile_coord_type), dimension(:), pointer :: tile_coord_f  ! input
        
    type(obs_param_type), intent(in) :: this_obs_param
    
    ! inout
    
    real,    intent(inout), dimension(N_catf) :: tmp_obs
    real,    intent(inout), dimension(N_catf) :: tmp_std_obs
    
    ! local variables
    
    real, parameter :: no_data_stats = -9999.
    
    real, parameter :: tol = 1e-2
    
    character(300) :: fname
    
    integer :: i, j, N_sclprm, N_poly, ind
    
    real :: edge_min, edge_max, edge_dx
    
    real :: tmpreal, x, x0, x1, y0, y1
    
    integer, dimension(:),   allocatable :: tmp_tile_id
    
    real,    dimension(:),   allocatable :: std_obs, std_mod, min_obs, max_obs
    
    real,    dimension(:,:), allocatable :: fit_coeff

    character(len=*), parameter :: Iam = 'scale_obs_sfmc_cdf'
    character(len=400) :: err_msg
    
    ! ------------------------------------------------------------------
    
    ! read scaling parameters from file
    
    fname = trim(this_obs_param%scalepath) // '/' // &
         trim(this_obs_param%scalename)
    
    if (logit) write (logunit,*)        'scaling obs species ', this_obs_param%species, ':'
    if (logit) write (logunit,'(400A)') '  reading ', trim(fname)
    
    open(10, file=fname, form='formatted', action='read')
    
    read(10,*) N_sclprm, N_poly, edge_min, edge_max, edge_dx 
    
    ! minimal consistency check
    
    if (N_catf>N_sclprm) then
       err_msg = 'N_sclprm too small'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if
    
    allocate( tmp_tile_id( N_sclprm           ))
    allocate( std_obs(     N_sclprm           ))
    allocate( std_mod(     N_sclprm           ))
    allocate( min_obs(     N_sclprm           ))
    allocate( max_obs(     N_sclprm           ))
    allocate( fit_coeff(   N_sclprm, N_poly+1 ))
    
    do i=1,N_sclprm
       
       read (10,*) tmp_tile_id(i), std_obs(i), std_mod(i),  &
            min_obs(i), max_obs(i), fit_coeff(i,:)
       
    end do
    
    close(10,status='keep')
    
    ! --------------------------------------------------------------
    
    ! scale observations
    
    do i=1,N_catf
       
       ! check for no-data-values in observation
       !  (any negative number could be no-data-value for observations)

       if (tmp_obs(i)>=0.)  then                    
          
          ! find ind for current tile id in scaling parameters
          
          if (tmp_tile_id(i)==tile_coord_f(i)%tile_id) then
             
             ind = i  ! educated guess for global domain
             
          else
             
             do ind=1,N_sclprm
                
                if (tmp_tile_id(ind)==tile_coord_f(i)%tile_id)  exit
                
             end do
             
             if (ind>N_sclprm) then
                err_msg = 'tile_id not found in scaling parameter file'
                call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
             end if
             
          end if
          
          
          ! make sure obs falls within range valid for scaling and
          ! check for no-data-value in fit parameters
          
          if ( (tmp_obs(i)>=edge_min)                       .and.          &
               (tmp_obs(i)<=edge_max)                       .and.          &
               (abs(fit_coeff(ind,1)-no_data_stats) > tol)  .and.          &
               (abs(fit_coeff(ind,2)-no_data_stats) > tol)        ) then 
             
             ! evaluate polynomial fit
             !
             ! fit_coeff(ind,1) is coeff for highest order
             ! fit_coeff(ind,N_poly+1) is constant term
             
             ! evaluate polynomial at tmp_obs if min_obs<=tmp_obs<=max_obs,
             ! otherwise at min_obs or max_obs (accordingly)
             
             x = min( max( tmp_obs(i), min_obs(ind) ), max_obs(ind) )
             
             tmpreal = fit_coeff(ind,1) 
             
             do j=1,N_poly
                
                tmpreal = tmpreal*x + fit_coeff(ind,j+1)
                
             end do
             
             if (tmp_obs(i)<min_obs(ind)) then
                
                ! linear interpolation between min(edges) and min_obs
                ! (NOTE: model and obs data must be in SAME units, 
                !  reichle, 22 Nov 2011)
                
                y1 = tmpreal
                y0 = edge_min
                x1 = min_obs(ind)
                x0 = edge_min
                
                tmp_obs(i) = (y1-y0)/(x1-x0)*( tmp_obs(i) - x0 ) + y0
                
             elseif (tmp_obs(i)>max_obs(ind)) then
                
                ! linear interpolation between max_obs and max(edges)
                ! (NOTE: model and obs data must be in SAME units, 
                !  reichle, 22 Nov 2011)
                
                y1 = edge_max
                y0 = tmpreal
                x1 = edge_max
                x0 = max_obs(ind)
                
                tmp_obs(i) = (y1-y0)/(x1-x0)*( tmp_obs(i) - x0 ) + y0
                
             else
                
                ! accept polynomial fit as is
                
                tmp_obs(i) = tmpreal
             
             end if
             
             ! scale observation error std
          
             tmp_std_obs(i) = std_mod(ind)/std_obs(ind)*tmp_std_obs(i)
             
          else
          
             tmp_obs(i) = this_obs_param%nodata
             
          end if
          
       end if

       ! qc check after scaling
       
       if ((tmp_obs(i)>edge_max) .or. (tmp_obs(i)<edge_min)) &
            tmp_obs(i) = this_obs_param%nodata
       
       
    end do
    
    deallocate( tmp_tile_id )
    deallocate( std_obs     )
    deallocate( std_mod     )
    deallocate( min_obs     )
    deallocate( max_obs     )
    deallocate( fit_coeff   )    

  end subroutine scale_obs_sfmc_cdf
  
  ! *****************************************************************
  
  subroutine scale_obs_tskin_zscore( N_catf, tile_coord_f,   &
       date_time, this_obs_param,                            &
       tmp_obs, tmp_std_obs )

    ! scale tskin obs to model climatology via standard-normal-deviate (zscore)
    ! scaling
    ! 
    ! use matlab functions "get_cdf_match_AMSR.m" and "get_model_and_obs_stats.m" 
    ! to create input scaling files
    !
    ! IMPORTANT: Make sure that model and obs data are in the SAME UNITS prior
    !            to generating the input scaling files with the matlab routines.  
    
    ! reichle, 14 Oct 2005
    !
    ! reichle, 22 Nov 2011 - renamed subroutine, minor clean-up, added comments
    
    implicit none
    
    integer, intent(in) :: N_catf
        
    type(tile_coord_type), dimension(:), pointer :: tile_coord_f  ! input
    
    type(date_time_type), intent(in) :: date_time
    
    type(obs_param_type), intent(in) :: this_obs_param
    
    ! inout
    
    real,    intent(inout), dimension(N_catf) :: tmp_obs
    real,    intent(inout), dimension(N_catf) :: tmp_std_obs
    
    ! ----------------------------------------------------------
    
    ! local variables
    
    real, parameter :: no_data_stats = -9999.
    
    real, parameter :: tol = 1e-2
    
    character(3), dimension(12) :: month_string = (/ &
         'Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun',   &
         'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec' /)
    
    ! -------------------
    
    character(300) :: fname
    
    character(2) :: tmpchar2
    
    integer :: i, ind, N_sclprm
    
    real :: tmpreal
    
    integer, dimension(:), allocatable :: sclprm_tile_id
    
    real, dimension(:), allocatable :: sclprm_lon,      sclprm_lat 
    real, dimension(:), allocatable :: sclprm_mean_obs, sclprm_std_obs
    real, dimension(:), allocatable :: sclprm_mean_mod, sclprm_std_mod
    
    character(len=*), parameter :: Iam = ' scale_obs_tskin_zscore'
    character(len=400) :: err_msg
    
    ! ------------------------------------------------------------------
    
    write (tmpchar2, '(i2.2)') date_time%hour
    
    ! read scaling parameters from file
    
    fname = trim(this_obs_param%scalepath) // '/' // &
         trim(this_obs_param%scalename)    //        &
         month_string(date_time%month)     // '_' // &
         tmpchar2 // 'z.bin'
    
    if (logit) write (logunit,*)        'scaling obs species ', this_obs_param%species, ':'
    if (logit) write (logunit,'(400A)') '  reading ', trim(fname)
    
    open(10, file=fname, form='unformatted',convert='big_endian', action='read')
    
    read(10) N_sclprm
    
    allocate(sclprm_tile_id(N_sclprm))    
    allocate(sclprm_lon(N_sclprm))     
    allocate(sclprm_lat(N_sclprm))          
    allocate(sclprm_mean_obs(N_sclprm))     
    allocate(sclprm_std_obs(N_sclprm))      
    allocate(sclprm_mean_mod(N_sclprm))     
    allocate(sclprm_std_mod(N_sclprm))      
    
    read(10) sclprm_tile_id
    read(10) sclprm_lon
    read(10) sclprm_lat 
    read(10) sclprm_mean_obs
    read(10) sclprm_std_obs
    read(10) sclprm_mean_mod
    read(10) sclprm_std_mod 
    
    close(10,status='keep')
    
    ! minimal consistency check
    
    if (N_catf>N_sclprm) then
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'something is wrong')
    end if
    
    ! --------------------------------------------------------------
    
    ! scale observations (at this point all obs are of type 
    ! isccp_tskin_gswp2_v1 because of the way the subroutine is called
    ! from subroutine read_obs())
    
    do i=1,N_catf
       
       ! check for no-data-values in observation (any neg Tskin is no_data)
       
       if (tmp_obs(i)>=0.) then
          
          ! find ind for current tile id in scaling parameters
          
          do ind=1,N_sclprm
             
             if (sclprm_tile_id(ind)==tile_coord_f(i)%tile_id)  exit
             
          end do
          
          ! sanity check (against accidental use of wrong tile space)
          
          if ( abs(tile_coord_f(i)%com_lat-sclprm_lat(ind))>tol  .or.             &
               abs(tile_coord_f(i)%com_lon-sclprm_lon(ind))>tol        ) then
             err_msg = 'something wrong'
             call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
          end if
          
          ! check for no-data-values in observation and fit parameters
          ! (any negative number could be no-data-value for observations)
          
          if ( sclprm_mean_obs(ind) == sclprm_mean_obs(ind) .and.          &   ! false if NaN
               sclprm_mean_mod(ind) == sclprm_mean_mod(ind) .and.          &   ! false if NaN
               sclprm_std_obs( ind) == sclprm_std_obs( ind) .and.          &   ! false if NaN
               sclprm_std_mod( ind) == sclprm_std_mod( ind) .and.          &   ! false if NaN
               sclprm_mean_obs(ind) >  0.                   .and.          &
               sclprm_mean_mod(ind) >  0.                   .and.          &
               sclprm_std_obs( ind) >= 0.                   .and.          &
               sclprm_std_mod( ind) >= 0.                          ) then
             
             ! scale via standard normal deviates
             
             tmpreal = sclprm_std_mod(ind)/sclprm_std_obs(ind) 
             
             tmp_obs(i) = sclprm_mean_mod(ind)                       &
                  + tmpreal*(tmp_obs(i)-sclprm_mean_obs(ind)) 
                          
             ! scale observation error std
             
             tmp_std_obs(i) = tmpreal*tmp_std_obs(i)
             
          else
             
             tmp_obs(i) = this_obs_param%nodata
             
          end if
          
       end if
       
    end do
    
    deallocate(sclprm_tile_id)
    deallocate(sclprm_lon)     
    deallocate(sclprm_lat)          
    deallocate(sclprm_mean_obs)     
    deallocate(sclprm_std_obs)      
    deallocate(sclprm_mean_mod)     
    deallocate(sclprm_std_mod)      
    
  end subroutine scale_obs_tskin_zscore

 
  ! *****************************************************************
  
  subroutine scale_obs_sfmc_zscore( N_catf, tile_coord_f,       &
       date_time, this_obs_param, tmp_lon, tmp_lat, tmp_time,   &
       tmp_obs, tmp_std_obs )
    
    ! scale sfmc or sfds obs to model climatology via standard-normal-deviate (zscore)
    ! scaling using seasonally varying (pentad) stats
    ! Grid information is read from a NetCDF file   
    ! 
    ! Scaling parameters are read from a NetCDF file that contains the following:
    !  variables:
    !  int version ;
    !  double ll_lon ;
    !          ll_lon:standard_name = "longitude of lower left corner" ;
    !  double ll_lat ;
    !          ll_lat:standard_name = "latitude of lower left corner" ;
    !  double d_lon ;
    !          d_lon:standard_name = "longitude grid spacing" ;
    !  double d_lat ;
    !          d_lat:standard_name = "latitude grid spacing" ;
    !  int pentad(pentad) ;
    !          pentad:standard_name = "pentad" ;
    !  double start_time(pentad) ;
    !          start_time:standard_name = "start time" ;
    !  double end_time(pentad) ;
    !          end_time:standard_name = "end time" ;
    !  double o_mean(pentad, lon, lat) ;
    !          o_mean:standard_name = "observation mean" ;
    !  double o_std(pentad, lon, lat) ;
    !          o_std:standard_name = "observation standard deviation" ;
    !  double m_mean(pentad, lon, lat) ;
    !          m_mean:standard_name = "model mean" ;
    !  double m_std(pentad, lon, lat) ;
    !          m_std:standard_name = "model standard deviation" ;
    !  double m_min(lon, lat) ;
    !          m_min:standard_name = "model minimum" ;
    !  double m_max(lon, lat) ;
    !          m_max:standard_name = "model maximum" ;
    !  double n_data(pentad, lon, lat) ;
    !          n_data:standard_name = "number of data points" ;
    !
    ! A M Fox, reichle, April 2023
    
    use netcdf   
    implicit none
    
    integer, intent(in) :: N_catf
    
    type(tile_coord_type), dimension(:), pointer :: tile_coord_f    ! input
    
    type(date_time_type), intent(in) :: date_time
    
    type(obs_param_type), intent(in) :: this_obs_param

    real,    intent(in),    dimension(N_catf) :: tmp_lon, tmp_lat
    real*8,  intent(in),    dimension(N_catf) :: tmp_time         ! J2000 seconds
        
    ! inout
    
    real,    intent(inout), dimension(N_catf) :: tmp_obs
    real,    intent(inout), dimension(N_catf) :: tmp_std_obs
       
    ! -------------------
    
    character(300) :: fname
    
    integer :: i, ind, pp, j_ind, i_ind
    integer :: ncid, varid, ierr, ierr2
    integer :: pentad_dimid, lon_dimid, lat_dimid
    integer :: N_pentad, N_lon, N_lat
    integer :: pentad_varid
    integer :: o_mean_varid, o_std_varid, m_mean_varid, m_std_varid, m_min_varid, m_max_varid
    integer :: ll_lon_varid, ll_lat_varid, dlon_varid, dlat_varid
    integer, dimension(3) :: start, icount

    logical :: file_exists
    
    real :: tmpreal, this_lon, this_lat, ll_lon, ll_lat, dlon, dlat
    
    integer, dimension(:), allocatable :: sclprm_tile_id
    integer, dimension(:), allocatable :: pentads
    
    real, dimension(:,:), allocatable  :: sclprm_mean_obs, sclprm_std_obs
    real, dimension(:,:), allocatable  :: sclprm_mean_mod, sclprm_std_mod
    real, dimension(:,:), allocatable  :: sclprm_min_mod,  sclprm_max_mod
    
    character(len=*), parameter        :: Iam = ' scale_obs_sfmc_zscore'
    character(len=400) :: err_msg
    
    ! ------------------------------------------------------------------
    
    ! Read scaling parameters from file

    fname = trim(this_obs_param%scalepath) // '/' // &
         trim(this_obs_param%scalename) // '.nc4'
    
    if (logit) write (logunit,*)        'scaling obs species ', this_obs_param%species, ':'
    if (logit) write (logunit,'(400A)') '  reading ', trim(fname)

    ! Check if file exists

    inquire(file=fname, exist=file_exists)
          
    if (.not. file_exists) then
       
       err_msg = 'Scaling parameter file not found'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)             

    end if
    
    ! Determine pentad to use

    pp = date_time%pentad
    
    ! Open the NetCDF file

    ierr = nf90_open(fname, nf90_nowrite, ncid)

    ! Get the dimension and variable IDs

    ierr = nf90_inq_varid(ncid, 'll_lon',  ll_lon_varid)
    ierr = nf90_inq_varid(ncid, 'll_lat',  ll_lat_varid)
    ierr = nf90_inq_varid(ncid, 'd_lon',   dlon_varid)
    ierr = nf90_inq_varid(ncid, 'd_lat',   dlat_varid)

    ! Get the dimension sizes

    ierr = nf90_inq_dimid(ncid, 'pentad', pentad_dimid)
    ierr = nf90_inq_dimid(ncid, 'lon',    lon_dimid)
    ierr = nf90_inq_dimid(ncid, 'lat',    lat_dimid)
    
    ierr = nf90_inquire_dimension(ncid, pentad_dimid, len = N_pentad)
    ierr = nf90_inquire_dimension(ncid, lon_dimid,    len = N_lon)
    ierr = nf90_inquire_dimension(ncid, lat_dimid,    len = N_lat)
    
    ! Get the variable IDs

    ierr = nf90_inq_varid(ncid, 'o_mean', o_mean_varid)
    ierr = nf90_inq_varid(ncid, 'o_std',  o_std_varid)
    ierr = nf90_inq_varid(ncid, 'm_mean', m_mean_varid)
    ierr = nf90_inq_varid(ncid, 'm_std',  m_std_varid)
    ierr = nf90_inq_varid(ncid, 'm_min',  m_min_varid)
    ierr = nf90_inq_varid(ncid, 'm_max',  m_max_varid)    
    
    ! Read grid variables

    ierr = nf90_get_var(ncid, ll_lon_varid, ll_lon)
    ierr = nf90_get_var(ncid, ll_lat_varid, ll_lat)
    ierr = nf90_get_var(ncid, dlon_varid,   dlon)
    ierr = nf90_get_var(ncid, dlat_varid,   dlat)
    
    start  = [1,     1,     pp]
    icount = [N_lat, N_lon, 1 ]
    
    ! Read mean and std variables

    allocate(sclprm_mean_obs(N_lat, N_lon), sclprm_std_obs(N_lat, N_lon))
    allocate(sclprm_mean_mod(N_lat, N_lon), sclprm_std_mod(N_lat, N_lon))
    allocate(sclprm_min_mod( N_lat, N_lon), sclprm_max_mod(N_lat, N_lon))

    ierr  = nf90_get_var(ncid, o_mean_varid, sclprm_mean_obs, start, icount)
    ierr  = nf90_get_var(ncid, o_std_varid,  sclprm_std_obs,  start, icount)
    ierr  = nf90_get_var(ncid, m_mean_varid, sclprm_mean_mod, start, icount)
    ierr  = nf90_get_var(ncid, m_std_varid,  sclprm_std_mod,  start, icount)
    ierr  = nf90_get_var(ncid, m_min_varid,  sclprm_min_mod)
    ierr  = nf90_get_var(ncid, m_max_varid,  sclprm_max_mod)

    ! Close the netcdf file

    ierr = nf90_close(ncid)
    
    ! --------------------------------------------------------------
    
    ! Scale observations (at this point all obs are of same type because
    ! of the way the subroutine is called from subroutine read_obs()
    
    do i=1,N_catf
       
       ! Check for no-data-values in observation (any neg value is no_data)

       if (tmp_obs(i)>=0.) then
          
          ! ll_lon and ll_lat refer to lower left corner of grid cell
          ! (as opposed to the grid point in the center of the grid cell)
          
          this_lon = tmp_lon(i)
          this_lat = tmp_lat(i)
          
          ! Find indices for current tile lat and lon on scaling parameter grid

          i_ind = ceiling((this_lon - ll_lon)/dlon) 
          j_ind = ceiling((this_lat - ll_lat)/dlat) 
          
          ! Check for no-data-values in observation and fit parameters
          ! (any negative number could be no-data-value for observations)
          
          if ( sclprm_mean_obs(j_ind, i_ind) == sclprm_mean_obs(j_ind, i_ind) .and.  &   ! false if NaN
               sclprm_mean_mod(j_ind, i_ind) == sclprm_mean_mod(j_ind, i_ind) .and.  &   ! false if NaN
               sclprm_std_obs( j_ind, i_ind) == sclprm_std_obs( j_ind, i_ind) .and.  &   ! false if NaN
               sclprm_std_mod( j_ind, i_ind) == sclprm_std_mod( j_ind, i_ind) .and.  &   ! false if NaN
               sclprm_mean_obs(j_ind, i_ind) >  0.                            .and.  &
               sclprm_mean_mod(j_ind, i_ind) >  0.                            .and.  &
               sclprm_std_obs( j_ind, i_ind) >= 0.                            .and.  &
               sclprm_std_mod( j_ind, i_ind) >= 0.         ) then
             
             ! Scale via standard normal deviates
             
             tmpreal = sclprm_std_mod(j_ind, i_ind)/sclprm_std_obs(j_ind, i_ind) 
             
             tmp_obs(i) = sclprm_mean_mod(j_ind, i_ind)                       &
                  + tmpreal*(tmp_obs(i)-sclprm_mean_obs(j_ind, i_ind)) 
             
             ! Check of tmp_obs is within range of model climatology

             if (tmp_obs(i)<sclprm_min_mod(j_ind, i_ind)) then

                tmp_obs(i) = sclprm_min_mod(j_ind, i_ind)

             elseif (tmp_obs(i)>sclprm_max_mod(j_ind, i_ind)) then

                tmp_obs(i) = sclprm_max_mod(j_ind, i_ind)

             end if
            
             ! Scale observation error std
             
             tmp_std_obs(i) = tmpreal*tmp_std_obs(i)
             
          else
             
             tmp_obs(i) = this_obs_param%nodata
             
          end if
          
       end if
       
    end do
        
    deallocate(sclprm_mean_obs)     
    deallocate(sclprm_std_obs)      
    deallocate(sclprm_mean_mod)     
    deallocate(sclprm_std_mod)  
    deallocate(sclprm_min_mod)
    deallocate(sclprm_max_mod)    
    
  end subroutine scale_obs_sfmc_zscore

  ! *****************************************************************

  subroutine scale_obs_cygl1scal_zscore( N_catd, tile_coord, tile_grid_d, &
       date_time, this_obs_param, tmp_obs, tmp_std_obs )

    ! scale CYGNSS L1 scalar observations to model cygl1scal climatology using
    ! owner-tile pentad stats, either via standard-normal-deviate (zscore) scaling
    ! or via mean-only scaling.
    !
    ! The type of scaling is determined by the first 5 characters of the nml input
    ! "this_obs_param%scalename" (same convention as in scale_obs_Tb_zscore()):
    !
    !  'ScZS_' : Scale using ZScore (mean and std-dev)
    !  'ScMO_' : Scale using Mean Only (obs error std-dev is not scaled)
    !
    ! These first 5 characters are NOT part of the name of the scaling file.
    ! If scalename has neither prefix, z-score scaling is used and scalename is
    ! the name of the scaling file (original behavior).
    !
    ! Scaling parameters are read from a NetCDF file with schema_version = 1.0.
    ! The file is a dense global EASEv2_M36 owner grid, even for cropped
    ! experiments:
    !
    !  dimensions:
    !    pentad = 73
    !    x      = 964
    !    y      = 406
    !
    !  variables, shown here in Fortran NetCDF dimension order:
    !    o_mean(x, y, pentad)  [dB]  raw observed_y_db mean
    !    o_std( x, y, pentad)  [dB]  raw observed_y_db std-dev
    !    m_mean(x, y, pentad)  [dB]  model cygl1scal forecast-equivalent mean
    !    m_std( x, y, pentad)  [dB]  model cygl1scal forecast-equivalent std-dev
    !    n_data(x, y, pentad)  [-]   number of paired O/F samples
    !    m_min( x, y)          [dB]  model cygl1scal minimum
    !    m_max( x, y)          [dB]  model cygl1scal maximum
    !
    !  required global attributes:
    !    gridtype, schema_version, species_description,
    !    source_ind_base, source_i_offg, source_j_offg, ndata_min,
    !    std_epsilon
    !
    ! Runtime lookup uses tile_coord(i)%i_indg/j_indg.  For current M36 files,
    ! source_ind_base = source_i_offg = source_j_offg = 0, so the Fortran array
    ! subscripts are ii = tile_coord(i)%i_indg + 1 and jj = tile_coord(i)%j_indg + 1.

    use netcdf
    implicit none

    integer, intent(in) :: N_catd

    type(tile_coord_type), dimension(:), pointer :: tile_coord    ! input
    type(grid_def_type), intent(in)              :: tile_grid_d

    type(date_time_type), intent(in) :: date_time

    type(obs_param_type), intent(in) :: this_obs_param

    ! inout

    real, intent(inout), dimension(N_catd) :: tmp_obs
    real, intent(inout), dimension(N_catd) :: tmp_std_obs

    ! -------------------

    integer, parameter :: CYGNSS_L1_N_pentad_M36 = 73
    integer, parameter :: CYGNSS_L1_N_x_M36      = 964
    integer, parameter :: CYGNSS_L1_N_y_M36      = 406

    real,    parameter :: no_data_stats = -9999.
    real,    parameter :: tol           = 1e-2

    character(300) :: fname
    character(100) :: schema_version, gridtype, species_description

    integer :: i, pp, ii, jj, i0, j0
    integer :: ncid
    integer :: pentad_dimid, x_dimid, y_dimid
    integer :: o_mean_varid, o_std_varid, m_mean_varid, m_std_varid
    integer :: n_data_varid, m_min_varid, m_max_varid
    integer :: N_pentad, N_x, N_y
    integer :: source_ind_base, source_i_offg, source_j_offg
    integer, dimension(3) :: start, icount
    integer, dimension(3) :: xyp_dimids
    integer, dimension(2) :: xy_dimids
    integer :: N_scale_in, N_scaled
    integer :: N_reject_bounds, N_reject_NaN, N_reject_nodata
    integer :: N_reject_std, N_reject_N_data, N_reject_minmax

    logical :: file_exists, scale_mean_only

    character(80) :: tmpstring80

    real :: tmpreal, obs_tol, std_epsilon, ndata_min

    real, dimension(:,:), allocatable :: sclprm_mean_obs, sclprm_std_obs
    real, dimension(:,:), allocatable :: sclprm_mean_mod, sclprm_std_mod
    real, dimension(:,:), allocatable :: sclprm_N_data
    real, dimension(:,:), allocatable :: sclprm_min_mod,  sclprm_max_mod

    character(len=*), parameter :: Iam = ' scale_obs_cygl1scal_zscore'
    character(len=400) :: err_msg

    ! ------------------------------------------------------------------

    ! Read scaling parameters from file

    ! determine whether to scale mean and std-dev or mean only

    tmpstring80     = this_obs_param%scalename
    scale_mean_only = .false.

    if     (tmpstring80(1:5)=='ScZS_') then

       tmpstring80 = tmpstring80(6:80)

    elseif (tmpstring80(1:5)=='ScMO_') then

       scale_mean_only = .true.
       tmpstring80     = tmpstring80(6:80)

    end if

    fname = trim(this_obs_param%scalepath) // '/' // &
         trim(tmpstring80) // '.nc4'

    if (logit) write (logunit,*)        'scaling obs species ', this_obs_param%species, ':'
    if (logit) write (logunit,'(400A)') '  reading ', trim(fname)
    if (logit .and. scale_mean_only)       write (logunit,*) '  scaling mean only'
    if (logit .and. .not. scale_mean_only) write (logunit,*) '  scaling mean and std-dev (zscore)'

    inquire(file=fname, exist=file_exists)

    if (.not. file_exists) then
       err_msg = 'CYGNSS L1 scaling parameter file not found'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    pp = date_time%pentad
    obs_tol = abs(this_obs_param%nodata*nodata_tolfrac_generic)

    call read_obs_nc_check(nf90_open(fname, nf90_nowrite, ncid), Iam, 'open CYGNSS L1 scaling file')

    schema_version     = ''
    gridtype           = ''
    species_description = ''

    call read_obs_nc_check(nf90_get_att(ncid, NF90_GLOBAL, 'schema_version', schema_version), &
         Iam, 'read schema_version')
    call read_obs_nc_check(nf90_get_att(ncid, NF90_GLOBAL, 'gridtype', gridtype), &
         Iam, 'read gridtype')
    call read_obs_nc_check(nf90_get_att(ncid, NF90_GLOBAL, 'species_description', species_description), &
         Iam, 'read species_description')
    call read_obs_nc_check(nf90_get_att(ncid, NF90_GLOBAL, 'source_ind_base', source_ind_base), &
         Iam, 'read source_ind_base')
    call read_obs_nc_check(nf90_get_att(ncid, NF90_GLOBAL, 'source_i_offg', source_i_offg), &
         Iam, 'read source_i_offg')
    call read_obs_nc_check(nf90_get_att(ncid, NF90_GLOBAL, 'source_j_offg', source_j_offg), &
         Iam, 'read source_j_offg')
    call read_obs_nc_check(nf90_get_att(ncid, NF90_GLOBAL, 'ndata_min', ndata_min), &
         Iam, 'read ndata_min')
    call read_obs_nc_check(nf90_get_att(ncid, NF90_GLOBAL, 'std_epsilon', std_epsilon), &
         Iam, 'read std_epsilon')

    if (trim(schema_version) /= '1.0') then
       err_msg = 'unexpected CYGNSS L1 scaling schema_version: ' // trim(schema_version)
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    if (trim(gridtype) /= 'EASEv2_M36') then
       err_msg = 'unexpected CYGNSS L1 scaling gridtype: ' // trim(gridtype)
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    if (index(tile_grid_d%gridtype, 'EASEv2_M36') == 0) then
       err_msg = 'CYGNSS L1 scaling gridtype does not match model tile grid ' // &
            trim(tile_grid_d%gridtype)
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    if (trim(species_description) /= trim(this_obs_param%descr)) then
       err_msg = 'CYGNSS L1 scaling species_description does not match obs species descriptor'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    call read_obs_nc_check(nf90_inq_dimid(ncid, 'pentad', pentad_dimid), Iam, 'inq pentad dim')
    call read_obs_nc_check(nf90_inq_dimid(ncid, 'x',      x_dimid),      Iam, 'inq x dim')
    call read_obs_nc_check(nf90_inq_dimid(ncid, 'y',      y_dimid),      Iam, 'inq y dim')

    call read_obs_nc_check(nf90_inquire_dimension(ncid, pentad_dimid, len=N_pentad), &
         Iam, 'inquire pentad dim')
    call read_obs_nc_check(nf90_inquire_dimension(ncid, x_dimid,      len=N_x), &
         Iam, 'inquire x dim')
    call read_obs_nc_check(nf90_inquire_dimension(ncid, y_dimid,      len=N_y), &
         Iam, 'inquire y dim')

    if (N_pentad /= CYGNSS_L1_N_pentad_M36 .or. &
         N_x      /= CYGNSS_L1_N_x_M36      .or. &
         N_y      /= CYGNSS_L1_N_y_M36) then
       err_msg = 'unexpected CYGNSS L1 scaling dimensions for EASEv2_M36'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    if (pp < 1 .or. pp > N_pentad) then
       err_msg = 'date_time%pentad out of range for CYGNSS L1 scaling file'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    call read_obs_nc_check(nf90_inq_varid(ncid, 'o_mean', o_mean_varid), Iam, 'inq o_mean')
    call read_obs_nc_check(nf90_inq_varid(ncid, 'o_std',  o_std_varid),  Iam, 'inq o_std')
    call read_obs_nc_check(nf90_inq_varid(ncid, 'm_mean', m_mean_varid), Iam, 'inq m_mean')
    call read_obs_nc_check(nf90_inq_varid(ncid, 'm_std',  m_std_varid),  Iam, 'inq m_std')
    call read_obs_nc_check(nf90_inq_varid(ncid, 'n_data', n_data_varid), Iam, 'inq n_data')
    call read_obs_nc_check(nf90_inq_varid(ncid, 'm_min',  m_min_varid),  Iam, 'inq m_min')
    call read_obs_nc_check(nf90_inq_varid(ncid, 'm_max',  m_max_varid),  Iam, 'inq m_max')

    xyp_dimids = (/ x_dimid, y_dimid, pentad_dimid /)
    xy_dimids  = (/ x_dimid, y_dimid /)

    call read_obs_nc_check_var_dims(ncid, o_mean_varid, xyp_dimids, Iam, 'o_mean')
    call read_obs_nc_check_var_dims(ncid, o_std_varid,  xyp_dimids, Iam, 'o_std')
    call read_obs_nc_check_var_dims(ncid, m_mean_varid, xyp_dimids, Iam, 'm_mean')
    call read_obs_nc_check_var_dims(ncid, m_std_varid,  xyp_dimids, Iam, 'm_std')
    call read_obs_nc_check_var_dims(ncid, n_data_varid, xyp_dimids, Iam, 'n_data')
    call read_obs_nc_check_var_dims(ncid, m_min_varid,  xy_dimids,  Iam, 'm_min')
    call read_obs_nc_check_var_dims(ncid, m_max_varid,  xy_dimids,  Iam, 'm_max')

    start  = (/ 1,   1,   pp /)
    icount = (/ N_x, N_y, 1  /)

    allocate(sclprm_mean_obs(N_x, N_y), sclprm_std_obs(N_x, N_y))
    allocate(sclprm_mean_mod(N_x, N_y), sclprm_std_mod(N_x, N_y))
    allocate(sclprm_N_data(  N_x, N_y))
    allocate(sclprm_min_mod( N_x, N_y), sclprm_max_mod(N_x, N_y))

    call read_obs_nc_check(nf90_get_var(ncid, o_mean_varid, sclprm_mean_obs, start, icount), &
         Iam, 'read o_mean')
    call read_obs_nc_check(nf90_get_var(ncid, o_std_varid,  sclprm_std_obs,  start, icount), &
         Iam, 'read o_std')
    call read_obs_nc_check(nf90_get_var(ncid, m_mean_varid, sclprm_mean_mod, start, icount), &
         Iam, 'read m_mean')
    call read_obs_nc_check(nf90_get_var(ncid, m_std_varid,  sclprm_std_mod,  start, icount), &
         Iam, 'read m_std')
    call read_obs_nc_check(nf90_get_var(ncid, n_data_varid, sclprm_N_data,   start, icount), &
         Iam, 'read n_data')
    call read_obs_nc_check(nf90_get_var(ncid, m_min_varid,  sclprm_min_mod), Iam, 'read m_min')
    call read_obs_nc_check(nf90_get_var(ncid, m_max_varid,  sclprm_max_mod), Iam, 'read m_max')

    call read_obs_nc_check(nf90_close(ncid), Iam, 'close CYGNSS L1 scaling file')

    ! --------------------------------------------------------------

    ! Scale observations by owner tile.  Negative values are valid dB values;
    ! fail closed only for nodata/NaN obs or invalid climatological stats.

    N_scale_in        = 0
    N_scaled          = 0
    N_reject_bounds   = 0
    N_reject_NaN      = 0
    N_reject_nodata   = 0
    N_reject_std      = 0
    N_reject_N_data   = 0
    N_reject_minmax   = 0

    do i=1,N_catd

       if (tmp_obs(i) == tmp_obs(i) .and. &
            abs(tmp_obs(i)-this_obs_param%nodata) > obs_tol) then

          N_scale_in = N_scale_in + 1

          ! Convert from global owner-tile coordinates to the file's
          ! zero-based x/y coordinate variables, then to Fortran subscripts.

          i0 = tile_coord(i)%i_indg - source_i_offg - source_ind_base
          j0 = tile_coord(i)%j_indg - source_j_offg - source_ind_base

          ii = i0 + 1
          jj = j0 + 1

          if (ii < 1 .or. ii > N_x .or. jj < 1 .or. jj > N_y) then

             tmp_obs(i) = this_obs_param%nodata
             tmp_std_obs(i) = this_obs_param%nodata
             N_reject_bounds = N_reject_bounds + 1

          elseif ( sclprm_mean_obs(ii, jj) /= sclprm_mean_obs(ii, jj) .or. &   ! true if NaN
                   sclprm_mean_mod(ii, jj) /= sclprm_mean_mod(ii, jj) .or. &   ! true if NaN
                   sclprm_std_obs( ii, jj) /= sclprm_std_obs( ii, jj) .or. &   ! true if NaN
                   sclprm_std_mod( ii, jj) /= sclprm_std_mod( ii, jj) .or. &   ! true if NaN
                   sclprm_N_data(  ii, jj) /= sclprm_N_data(  ii, jj) .or. &   ! true if NaN
                   sclprm_min_mod( ii, jj) /= sclprm_min_mod( ii, jj) .or. &   ! true if NaN
                   sclprm_max_mod( ii, jj) /= sclprm_max_mod( ii, jj) ) then

             tmp_obs(i) = this_obs_param%nodata
             tmp_std_obs(i) = this_obs_param%nodata
             N_reject_NaN = N_reject_NaN + 1

          elseif ( abs(sclprm_mean_obs(ii, jj)-no_data_stats) <= tol .or. &
                   abs(sclprm_mean_mod(ii, jj)-no_data_stats) <= tol .or. &
                   abs(sclprm_std_obs( ii, jj)-no_data_stats) <= tol .or. &
                   abs(sclprm_std_mod( ii, jj)-no_data_stats) <= tol .or. &
                   abs(sclprm_N_data(  ii, jj)-no_data_stats) <= tol .or. &
                   abs(sclprm_min_mod( ii, jj)-no_data_stats) <= tol .or. &
                   abs(sclprm_max_mod( ii, jj)-no_data_stats) <= tol ) then

             tmp_obs(i) = this_obs_param%nodata
             tmp_std_obs(i) = this_obs_param%nodata
             N_reject_nodata = N_reject_nodata + 1

          elseif ( (.not. scale_mean_only) .and.                          &
                   ( sclprm_std_obs(ii, jj) <= std_epsilon .or.           &
                     sclprm_std_mod(ii, jj) <= std_epsilon ) ) then

             tmp_obs(i) = this_obs_param%nodata
             tmp_std_obs(i) = this_obs_param%nodata
             N_reject_std = N_reject_std + 1

          elseif (sclprm_N_data(ii, jj) < ndata_min) then

             tmp_obs(i) = this_obs_param%nodata
             tmp_std_obs(i) = this_obs_param%nodata
             N_reject_N_data = N_reject_N_data + 1

          elseif (sclprm_min_mod(ii, jj) > sclprm_max_mod(ii, jj)) then

             tmp_obs(i) = this_obs_param%nodata
             tmp_std_obs(i) = this_obs_param%nodata
             N_reject_minmax = N_reject_minmax + 1

          else

             if (scale_mean_only) then

                ! adjust mean only (obs error std-dev is not scaled)

                tmp_obs(i) = tmp_obs(i)                                   &
                     - sclprm_mean_obs(ii, jj) + sclprm_mean_mod(ii, jj)

             else

                tmpreal = sclprm_std_mod(ii, jj)/sclprm_std_obs(ii, jj)

                tmp_obs(i) = sclprm_mean_mod(ii, jj)                      &
                     + tmpreal*(tmp_obs(i)-sclprm_mean_obs(ii, jj))

                tmp_std_obs(i) = tmpreal*tmp_std_obs(i)

             end if

             ! limit scaled obs to range of model values (zscore and mean only)

             tmp_obs(i) = max(sclprm_min_mod(ii, jj),                     &
                  min(sclprm_max_mod(ii, jj), tmp_obs(i)))
             N_scaled = N_scaled + 1

          end if

       else

          tmp_obs(i) = this_obs_param%nodata
          tmp_std_obs(i) = this_obs_param%nodata

       end if

    end do

    if (logit) then
       write (logunit,*) 'CYGNSS L1 scaling obs input: ', N_scale_in
       write (logunit,*) 'CYGNSS L1 scaling obs scaled: ', N_scaled
       write (logunit,*) 'CYGNSS L1 scaling obs rejected out-of-grid: ', N_reject_bounds
       write (logunit,*) 'CYGNSS L1 scaling obs rejected NaN stats: ', N_reject_NaN
       write (logunit,*) 'CYGNSS L1 scaling obs rejected nodata stats: ', N_reject_nodata
       write (logunit,*) 'CYGNSS L1 scaling obs rejected std threshold: ', N_reject_std
       write (logunit,*) 'CYGNSS L1 scaling obs rejected n_data threshold: ', N_reject_N_data
       write (logunit,*) 'CYGNSS L1 scaling obs rejected min/max: ', N_reject_minmax
    end if

    deallocate(sclprm_mean_obs)
    deallocate(sclprm_std_obs)
    deallocate(sclprm_mean_mod)
    deallocate(sclprm_std_mod)
    deallocate(sclprm_N_data)
    deallocate(sclprm_min_mod)
    deallocate(sclprm_max_mod)

  end subroutine scale_obs_cygl1scal_zscore
  
  ! ********************************************************************************
  
  subroutine scale_obs_Tb_zscore( N_catf, tile_coord_f, date_time, this_obs_param,   &
       tmp_obs, tmp_std_obs, tmp_assim )
    
    ! Scale Tb obs to model climatology via standard-normal-deviate (zscore)
    ! scaling or mean-only scaling.
    !
    ! The type of scaling is determined by the first 5 characters of the 
    ! nml input "this_obs_param%scalename" as follows:
    !
    !  this_obs_param%scalename = 'ScZS_' : Scale using ZScore (mean and std-dev)
    !  this_obs_param%scalename = 'ScMO_' : Scale using Mean Only
    !
    ! These first 5 characters are NOT part of the file name for the scaling file.
    !
    ! Use matlab functions "get_model_and_obs_clim_stats_oct11.m" 
    ! and "scaling_prep_multi_year.m" by Gabrielle De Lannoy to create 
    ! global input scaling files for each pentad.
    !    
    ! Note that the tiles in the input scaling parameter files do NOT need
    ! to be in the same order  as in the domain tile_coord_f vector (although
    ! the fastest execution is obtained when the scaling parameter files
    ! and the domain tile_coord_f vector are for exactly the same tiles in 
    ! the same order.
    !
    ! The vector "tmp_obs" is of length N_catf.  The observations in "tmp_obs"
    ! are mapped into tile space ONLY for book-keeping (each observation has
    ! been assigned to a model tile).  The observations are not necessarily
    ! representative of the assigned tile and could be for a larger area.
    ! The scaling parameter file therefore is specific to a model tile space.
    ! Global scaling parameter files *can* be used with subdomains. 
    !
    ! Valid statistics are not necessarily available for each observed 
    ! location and day-of-year.
    !
    ! Gabrielle De Lannoy (GDL), 10 Sep 2012 - first draft 
    ! reichle,                   12 Oct 2012 - revised and merged into CVS trunk
    ! reichle,                    6 Jun 2016 - keep obs that can *not* be scaled, 
    !                                           but set tmp_assim=.false.

    implicit none
    
    integer, intent(in) :: N_catf
        
    type(tile_coord_type), dimension(:), pointer :: tile_coord_f  ! input
    
    type(date_time_type), intent(in) :: date_time
    
    type(obs_param_type), intent(in) :: this_obs_param
    
    ! inout
    
    real,    intent(inout), dimension(N_catf) :: tmp_obs
    real,    intent(inout), dimension(N_catf) :: tmp_std_obs
    logical, intent(inout), dimension(N_catf) :: tmp_assim
    
    ! ----------------------------------------------------------
    
    ! local variables
    
    real,    parameter :: no_data_stats = -9999.
    
    real,    parameter :: tol = 1e-2
            
    ! -------------------
        
    logical        :: hpol, scale_mean_only
    
    character(300) :: fname
    
    character( 80) :: tmpstring80
    character(  2) :: tmpstring2, orbit_flag
    
    integer        :: i, ind, istat, ind_angle
    
    integer        :: asc_flag, N_data_min, N_sclprm, N_ang
    
    real           :: tmpreal
    
    integer, dimension(:), allocatable :: sclprm_tile_id
    
    real,    dimension(:), allocatable :: sclprm_ang
    real,    dimension(:), allocatable :: sclprm_lon,      sclprm_lat 
    real,    dimension(:), allocatable :: sclprm_mean_obs, sclprm_std_obs
    real,    dimension(:), allocatable :: sclprm_mean_mod, sclprm_std_mod
    
    character(len=*), parameter :: Iam = 'scale_obs_Tb_zscore'
    character(len=400) :: err_msg

    ! ------------------------------------------------------------------
    
    ! determine whether to scale mean and std-dev or mean only

    tmpstring80 = this_obs_param%scalename
    
    if     (tmpstring80(1:5)=='ScZS_') then
       
       scale_mean_only = .false.
       
    elseif (tmpstring80(1:5)=='ScMO_') then
       
       scale_mean_only = .true.
       
    else
       
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'unknown scaling method')
       
    end if

    ! assemble the name of the file with scaling parameters
    !
    ! - first 5 chars of this_obs_param%scalename are NOT part of the file name
    ! - different scaling files for each orbit and pentad
    
    if     (this_obs_param%orbit==1) then
       
       orbit_flag = '_A'
       
    elseif (this_obs_param%orbit==2) then
       
       orbit_flag = '_D'

    else
       
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'unknown orbit')
       
    end if
    
    write (tmpstring2, '(i2.2)') date_time%pentad
    
    fname =                                                 &
         trim(this_obs_param%scalepath)       // '/'  //    &
         trim(this_obs_param%scalename(6:80)) //            &
         orbit_flag // '_p' // tmpstring2 // '.bin'
    
    if (logit) write (logunit,*)        'scaling obs species ', this_obs_param%species, ':'
    if (logit) write (logunit,'(400A)') '  reading ', trim(fname)
    
    open(10, file=fname, form='unformatted',convert='big_endian',status='old', &
         access='SEQUENTIAL', iostat=istat)
    
    if (istat/=0) then
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'could not open file')
    end if
    

    ! read file header 
    !
    ! file format of scaling files mirrors that of pre-processed SMOS obs files

    read(10) asc_flag, N_data_min
    read(10)                 ! start time of interval for stats computation (not used)
    read(10)                 ! end   time of interval for stats computation (not used)
    read(10) N_sclprm, N_ang

    ! minimal consistency checks

    if ( (this_obs_param%orbit==1 .and. asc_flag/=1) .or.       &
         (this_obs_param%orbit==2 .and. asc_flag/=0)      ) then
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'orbit mismatch')
    end if
    
    if (logit) write (logunit,*) '  asc_flag   = ', asc_flag
    if (logit) write (logunit,*) '  N_data_min = ', N_data_min
    if (logit) write (logunit,*) '  N_sclprm   = ', N_sclprm
    if (logit) write (logunit,*) '  N_ang      = ', N_ang
    
    allocate(sclprm_ang(     N_ang   ))
    
    allocate(sclprm_lon(     N_sclprm))
    allocate(sclprm_lat(     N_sclprm))
    allocate(sclprm_tile_id( N_sclprm))
    
    allocate(sclprm_mean_obs(N_sclprm))     
    allocate(sclprm_std_obs( N_sclprm))      
    allocate(sclprm_mean_mod(N_sclprm))     
    allocate(sclprm_std_mod( N_sclprm)) 

    ! read angle and location information
    
    read(10) sclprm_ang
    
    read(10) sclprm_lon      !only valid values where obs were available
    read(10) sclprm_lat      !only valid values where obs were available
    read(10) sclprm_tile_id
    
    ! find the index for the angle of interest
    ! NOTE: after processing of namelist inputs, each species 
    !       has a unique angle (see subroutine read_ens_upd_inputs())
    
    ind_angle = -9999
    
    do i=1,N_ang
       
       if (abs(sclprm_ang(i)-this_obs_param%ang(1))<0.01)  ind_angle = i
       
    end do
    
    if (ind_angle<0) then
       err_msg = 'problem with incidence angle'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if
    
    ! need h-pol or v-pol?
    
    if     (this_obs_param%pol==1) then
       
       hpol = .true.
       
    elseif (this_obs_param%pol==2) then
       
       hpol = .false.
       
    else
       
       err_msg = 'unknown polarization'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       
    end if
    
    ! read scaling parameters
    !
    ! for each field, loop over all angles, read stats for angle of interest
    !
    ! blocks (1- 5) after header: Tbh stats
    ! blocks (6-10) after header: Tbv stats
    
    if (.not. hpol) then  ! in case of V-pol, skip through H-pol entries
       
       do i=1,N_ang ! block 1 - mean_obs Tbh           
          read(10) 
       end do
       
       do i=1,N_ang ! block 2 - std_obs Tbh           
          read(10) 
       end do
       
       do i=1,N_ang ! block 3 - mean_mod Tbh           
          read(10) 
       end do
       
       do i=1,N_ang ! block 4 - std_mod Tbh           
          read(10) 
       end do
       
       do i=1,N_ang ! block 5 - N_data Tbh          
          read(10)  
       end do
       
    end if
    
    ! from each block, read stats for angle of interest
    
    do i=1,N_ang           ! block 1 (h-pol) or 6 (v-pol) - mean_obs 
       
       if (i==ind_angle) then
          read(10) sclprm_mean_obs
       else
          read(10)
       end if
       
    end do
    
    do i=1,N_ang           ! block 2 (h-pol) or 7 (v-pol) - std_obs
       
       if (i==ind_angle) then
          read(10) sclprm_std_obs
       else
          read(10)
       end if
       
    end do
    
    do i=1,N_ang           ! block 3 (h-pol) or 8 (v-pol) - mean_mod
       
       if (i==ind_angle) then
          read(10) sclprm_mean_mod
       else
          read(10)
       end if
       
    end do
    
    do i=1,N_ang           ! block 4 (h-pol) or 9 (v-pol) - std_mod
       
       if (i==ind_angle) then
          read(10) sclprm_std_mod
       else
          read(10)
       end if
       
    end do
    
    !do i=1,N_ang           ! block 5 (h-pol) or 10 (v-pol) - N_data
    !   
    !   if (i==ind_angle) then
    !      read(10) sclprm_Ndata
    !   else
    !      read(10)
    !   end if
    !   
    !end do
    
    close(10,status='keep')
    
       
    ! --------------------------------------------------------------
    
    ! scale observations (at this point all obs are of type Tb because 
    ! of the way the subroutine is called from subroutine read_obs())
    
    do i=1,N_catf
       
       ! check for no-data-values in observation (any neg Tb is no_data)
       
       if (tmp_obs(i)>=0.) then
          
          ! find ind for current tile id in scaling parameters

          ind = -9999  ! initialize to negative integer
          
          if (N_sclprm==N_catf) then
             
             ! try an educated guess (to avoid an additional loop)
             
             if (sclprm_tile_id(i)==tile_coord_f(i)%tile_id)  ind = i  
             
          end if
          
          if (ind<0) then  ! the educated guess failed, try again
             
             do ind=1,N_sclprm
                
                if (sclprm_tile_id(ind)==tile_coord_f(i)%tile_id)  exit
                
             end do

             if (ind>N_sclprm) then
                err_msg = 'tile_id not found in scaling parameter file'
                call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
             end if

          end if
          
          ! check for no-data-values in observation and fit parameters
          ! (any negative number could be no-data-value for observations)
          
          if ( sclprm_mean_obs(ind) == sclprm_mean_obs(ind) .and.  &   ! false if NaN
               sclprm_mean_mod(ind) == sclprm_mean_mod(ind) .and.  &   ! false if NaN
               sclprm_std_obs( ind) == sclprm_std_obs( ind) .and.  &   ! false if NaN
               sclprm_std_mod( ind) == sclprm_std_mod( ind) .and.  &   ! false if NaN
               sclprm_mean_obs(ind) >  0.                   .and.  &
               sclprm_mean_mod(ind) >  0.                   .and.  &
               sclprm_std_obs( ind) >  0.                   .and.  &
               sclprm_std_mod( ind) >  0.          ) then
             
             
             ! sanity check (against accidental use of wrong tile space)
             
             if ( abs(tile_coord_f(i)%com_lat-sclprm_lat(ind))>tol .or.            &
                  abs(tile_coord_f(i)%com_lon-sclprm_lon(ind))>tol       ) then
                call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'something wrong')
             end if

             ! scale
             
             if (scale_mean_only) then
                   
                ! adjust mean only
                
                tmp_obs(i) =                                                   &
                     tmp_obs(i) - sclprm_mean_obs(ind) + sclprm_mean_mod(ind) 
                
             else
                
                ! scale via standard normal deviates
                
                tmpreal = sclprm_std_mod(ind)/sclprm_std_obs(ind) 
                
                tmp_obs(i) = sclprm_mean_mod(ind)                              &
                     + tmpreal*(tmp_obs(i)-sclprm_mean_obs(ind)) 
                
                ! scale observation error std
                
                tmp_std_obs(i) = tmpreal*tmp_std_obs(i)
                
             end if
             
          else
             
             ! keep unscaled obs, provide only "do not assimilate" info
             ! reichle, 6 Jun 2016

             tmp_assim(i) = .false.
             
             !tmp_obs(i) = this_obs_param%nodata
             
          end if
          
       end if
       
    end do
    
    deallocate(sclprm_ang)
    
    deallocate(sclprm_tile_id)
    deallocate(sclprm_lon)     
    deallocate(sclprm_lat)          
    
    deallocate(sclprm_mean_obs)     
    deallocate(sclprm_std_obs)      
    deallocate(sclprm_mean_mod)     
    deallocate(sclprm_std_mod) 
    
  end subroutine scale_obs_Tb_zscore
  
  ! *****************************************************************
  
  subroutine collect_obs(                                                             &
       work_path, exp_id, date_time, dtstep_assim,                                    &
       N_catl,                                                                        &
       N_catf, tile_coord_f, obs2tile_grid_f, tile_grid_g_ESMF,                       &
       N_tile_in_cell_ij_f, tile_num_in_cell_ij_f,                                    &
       N_catl_vec, low_ind, l2f,                                                      &
       N_obs_param, obs_param, N_obsl_max, write_obslog,                              &
       N_obsl, Observations_l, found_obs_f )
    
    ! check for observations that must be assimilated, 
    ! collect into measurement vector
    !
    ! a total of "N_obsl" observations are returned in "Observations_l"
    !
    ! 25 Jul 2005 - rewritten
    ! 10 Jun 2011 - re-structured for MPI, incl. removal of model-based QC 
    !               (now done in connection with get_obs_pred())
    ! 24 Dec 2013 - added "obslog" output files (not yet implemented for all readers!)
    ! 31 Dec 2014 - added time stamp to Observations
    ! 21 Mar 2014 - sort Observations_l by tilenum and then species to avoid lay-out 
    !                dependency for MPI parallel execution
    !  9 Nov 2026 - added input tile_grid_g_ESMF (ESMF grid of cube-sphere tile space) (amfox)

    implicit none
    
    character(*),                                 intent(in)  :: work_path
    character(*),                                 intent(in)  :: exp_id
    
    type(date_time_type),                         intent(in)  :: date_time
    
    integer,                                      intent(in)  :: dtstep_assim
    integer,                                      intent(in)  :: N_catl, N_catf

    integer, dimension(numprocs),                 intent(in)  :: N_catl_vec, low_ind

    integer, dimension(N_catl),                   intent(in)  :: l2f

    ! tile_coord_f of catchments in domain (length N_catf)
    
    type(tile_coord_type), dimension(:), pointer ::  tile_coord_f  ! input
    
    type(grid_def_type),                          intent(in)  :: obs2tile_grid_f

    type(ESMF_Grid),                              intent(in)  :: tile_grid_g_ESMF  ! needed for obs-to-tile mapping in cube-sphere tile space
    
    ! N_tile_in_cell_ij and tile_num_in_cell_ij are on the "full" domain
    !  and guaranteed to be allocated ONLY for the root_proc (see get_enkf_increments())

    integer, dimension(:,:),   pointer :: N_tile_in_cell_ij_f   ! input 
    integer, dimension(:,:,:), pointer :: tile_num_in_cell_ij_f ! input 
    
    integer,                                      intent(in)  :: N_obs_param
    
    type(obs_param_type), dimension(N_obs_param), intent(in)  :: obs_param  
    
    integer,                                      intent(in)  :: N_obsl_max
    
    logical,                                      intent(in)  :: write_obslog
    
    integer,                                      intent(out) :: N_obsl

    type(obs_type), dimension(N_obsl_max),        intent(out) :: Observations_l
    
    logical,                                      intent(out) :: found_obs_f

    ! ----------------------------
    
    ! locals
    
    logical :: found_obs, scaled_obs, any_scaled_obs

    integer :: obs_count, species
    integer :: ii, ind_start, ind_end, N_tmp, this_tilenum, this_tilenum_new
    
    real,   dimension(N_catl) :: tmp_obs,   tmp_std_obs,   tmp_lon,   tmp_lat
    real,   dimension(N_catf) :: tmp_obs_f, tmp_std_obs_f, tmp_lon_f, tmp_lat_f

    real*8, dimension(N_catl) :: tmp_time
    real*8, dimension(N_catf) :: tmp_time_f

    logical, dimension(N_catl) :: tmp_assim
    logical, dimension(N_catf) :: tmp_assim_f

    integer, dimension(numprocs) :: N_obsl_vec
    
    integer, dimension(N_obs_param) :: tmp_species
    
    integer, dimension(:), allocatable :: indx, tilenums
    
    character( 12) :: tmpstr12
    character(300) :: tmpstr300

    character(len=*), parameter :: Iam = 'collect_obs'
    character(len=400) :: err_msg
    
    ! ---------------------------------------------------------------

    if (logit) write (logunit,*) 'collecting observations...' 
    
    ! obs_count serves as counter for total number of observations,
    ! excluding no-data-values
    
    obs_count = 0

    any_scaled_obs = .false.      ! initialize
    
    ! ----------------------------------------------------------
    
    do species = 1,N_obs_param
       
       ! make sure species number here is consistent with
       !  definitions in nml input file
       
       if (obs_param(species)%species .ne. species) then
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'something wrong')
       end if
                 
       if (root_proc) then
          
          ! subroutine read_obs() reads all observations in obs files 
          ! (typically global) and returns a vector in (full domain) 
          ! tile space with the values of the observations (at most one
          ! observation per tile and per species)
                    
          call read_obs(                                                               &
               work_path, exp_id,                                                      &
               date_time, dtstep_assim, N_catf, tile_coord_f,                          &
               obs2tile_grid_f, tile_grid_g_ESMF,                                      &
               N_tile_in_cell_ij_f, tile_num_in_cell_ij_f,                             &
               obs_param(species), write_obslog,                                       &
               found_obs, scaled_obs,                                                  &
               tmp_obs_f, tmp_std_obs_f, tmp_lon_f, tmp_lat_f, tmp_time_f, tmp_assim_f )
          
          if (scaled_obs)  any_scaled_obs = .true.

       end if
       
       ! put "tmp_obs" (in "tile" space) into "compressed" vector "Observations_l"
       !
       ! each observation is "managed" ("administered") by the processor that 
       ! contains the tile to which the observation was assigned
       !
       ! the assignment of each observation to tile space does NOT imply that
       ! only the observations from one (local) processor impact the increments
       ! for that processor --> see "halo" below          
       
#ifdef LDAS_MPI
       
       call MPI_BCAST(found_obs, 1, MPI_LOGICAL, 0,mpicomm, mpierr)
       
#endif       
       
       if (found_obs)  then                                            
          
          ! map from full to local domain
          
          call f2l_real(   N_catf,N_catl,N_catl_vec,low_ind, tmp_obs_f,     tmp_obs)
          call f2l_real(   N_catf,N_catl,N_catl_vec,low_ind, tmp_std_obs_f, tmp_std_obs)
          call f2l_real(   N_catf,N_catl,N_catl_vec,low_ind, tmp_lon_f,     tmp_lon)
          call f2l_real(   N_catf,N_catl,N_catl_vec,low_ind, tmp_lat_f,     tmp_lat)

          call f2l_real8(  N_catf,N_catl,N_catl_vec,low_ind, tmp_time_f,    tmp_time)
          
          call f2l_logical(N_catf,N_catl,N_catl_vec,low_ind, tmp_assim_f,   tmp_assim)
          

          ! NOTE: "Observations" here are l(ocal) obs only
          
          call put_into_Observations( obs_param(species), N_obsl_max, N_catl, l2f,  &
               tmp_obs, tmp_std_obs, tmp_lon, tmp_lat, tmp_time, tmp_assim,         &
               obs_count, Observations_l )
          
       end if
       
    end do

#ifdef LDAS_MPI
       
    call MPI_BCAST(any_scaled_obs, 1, MPI_LOGICAL, 0,mpicomm, mpierr)

#endif

    N_obsl = obs_count

    ! -----------------------------------------------------------------
    !
    ! sort relevant elements of Observations_l by tilenum and then by species 
    ! to avoid lay-out dependency for MPI parallel execution
    ! - reichle, 21 March 2014
    
    if (N_obsl>1) then                        ! sort only if 2 or more obs
       
       allocate(indx(    N_obsl))
       
       allocate(tilenums(N_obsl))
       
       tilenums = Observations_l(1:N_obsl)%tilenum
       
       ! get index vector,   NOTE:  
       !                       nr_indexx() does not change input "arr"
       !                       nr_indexx() only works with *real* input "arr"
       
       call nr_indexx( N_obsl, real(tilenums), indx(1:N_obsl) )
       
       ! apply sort by tilenum
       
       Observations_l(1:N_obsl) = Observations_l(indx(1:N_obsl))
       
       ! now make sure that within each tilenum, Observations_l are sorted by species
       
       ind_start    = 1
       
       this_tilenum = Observations_l(ind_start)%tilenum
 
       do ii=2,N_obsl
          
          this_tilenum_new = Observations_l(ii)%tilenum

          if ( (this_tilenum_new/=this_tilenum) .or. (ii==N_obsl) ) then
             
             if ( (this_tilenum_new/=this_tilenum) .and. (ii<=N_obsl) ) then
                
                ind_end = ii-1
                
             else
                
                ind_end = N_obsl
                
             end if
             
             ! Observations_l(ind_start:ind_end) are the complete subset 
             !  of (local) obs with the same tilenum
             
             N_tmp   = ind_end - ind_start + 1

             if (N_tmp>1) then
                
                tmp_species(1:N_tmp) = Observations_l(ind_start:ind_end)%species
 
                ! get index vector for sorting by species (see NOTES above!)
                
                call nr_indexx( N_tmp, real(tmp_species(1:N_tmp)), indx(1:N_tmp) )
                
                ! apply sort by species
                
                indx(1:N_tmp) = indx(1:N_tmp) + ind_start - 1    ! add offset
                
                Observations_l(ind_start:ind_end) = Observations_l(indx(1:N_tmp))

             end if

             ! re-initialize
             
             ind_start    = ii
             
             this_tilenum = this_tilenum_new
             
          end if
          
       end do
       
       ! clean up
       
       deallocate(indx)
       deallocate(tilenums)

    end if

    ! -----------------------------------------------------------------
    !
    ! check whether number of obs exceeds max number allowed
    
    if (N_obsl>N_obsl_max) then
       err_msg = 'N_obsl > N_obsl_max, too many observations'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    end if

    ! make sure L1C_Tb obs are not assimilated at the same time/place where
    !  corresponding disaggregated L2AP_Tb observations are assimilated
    
    call turn_off_assim_SMAP_L1CTb(N_obs_param, obs_param, N_obsl, Observations_l)
    
    ! gather information about number of observations assigned to each processor
    
#ifdef LDAS_MPI
    
    call MPI_AllGather(                     &
         N_obsl,            1, MPI_integer, &
         N_obsl_vec,        1, MPI_integer, & 
         mpicomm, mpierr ) 
    
#else
    
    N_obsl_vec(1) = N_obsl
    
#endif
    
    if (any(N_obsl_vec>0)) then
       
       found_obs_f = .true.    ! found obs somewhere in full domain
       
    else
       
       found_obs_f = .false.    
       
    end if

    ! -----------------------------------------------------------------
    
    ! TO DO: scale Observations (note: no scaling for moisture contents)
    
    ! may be needed for multi-variate assimilation, reichle, 10 Jun 2011

    !!do i=1,N_obs
    !!   
    !!   select case (Observations(i)%species)
    !!      
    !!   case (5)
    !!      
    !!      Observations(i)%obs      = Observations(i)%obs     / scale_temp
    !!      Observations(i)%obsvar   = Observations(i)%obsvar  /(scale_temp**2)
    !!      
    !!   end select
    !!   
    !!end do
    
    ! -----------------------------------------------------------------

    ! determine total number of observations to be assimilated
    !
    ! NOTE: This number may be different from the total number of obs
    !       recorded in the "obslog" file because: 
    !  (i)  the number of obs recorded in the "obslog" file is
    !       before obs from separate files may have been aggregated
    !       to "super-obs", and
    !  (ii) older obs readers may not contribute to the "obslog" file.
    
    write (tmpstr12,'(i12)') sum(N_obsl_vec)   ! convert integer to string
    
    tmpstr300 =  'collect_obs(): read N_obsf = ' //  tmpstr12 //                 &
         ' [after obs-based QC, super-obbing'
    
    if (.not. any_scaled_obs) then
       
       tmpstr300 = trim(tmpstr300) // ']'
       
    else
       
       tmpstr300 = trim(tmpstr300) // ', scaling]'
       
    end if
    
    if (logit) write (logunit,'(400A)') trim(tmpstr300)
    
    ! -------------------------------------
    
  end subroutine collect_obs
  
  
  ! **************************************************************

  subroutine put_into_Observations( this_obs_param, N_obs_max, N_catf, l2f,   &
       tmp_obs, tmp_std_obs, tmp_lon, tmp_lat, tmp_time, tmp_assim,           &
       obs_count, Observations )
    
    ! Put one type of observations into the general "Observations" vector:
    !  throw out no-data-values and keep track of which components have 
    !  been filled ("obs_count")
    ! All observations (except no-data-values) are included at this stage
    !  regardless of whether they will be assimilated or whether only
    !  innovations will be computed.
    !
    ! added "l2f" index vector that maps "local" tilenum to tilenum 
    ! within "full" domain
    ! - reichle, 17 Oct 2011
    !
    ! reichle, 31 Jan 2014: added "tmp_time"
    ! reichle,  6 Jun 2016: added flag "tmp_assim" to facilitate retaining unscaled obs
    
    implicit none
    
    type(obs_param_type), intent(in)  :: this_obs_param
    
    integer, intent(in) :: N_obs_max, N_catf 

    integer, dimension(N_catf), intent(in) :: l2f

    real,    dimension(N_catf), intent(in) :: tmp_obs, tmp_std_obs, tmp_lon, tmp_lat

    real*8,  dimension(N_catf), intent(in) :: tmp_time

    logical, dimension(N_catf), intent(in) :: tmp_assim
    
    integer,                              intent(inout) :: obs_count
    
    type(obs_type), dimension(N_obs_max), intent(inout) :: Observations  
    
    ! ------------------------------------------------------

    integer :: i
    
    real :: nodatavalue, tol
    
    ! ------------------------------------------------------
   
    nodatavalue = this_obs_param%nodata
    
    tol = abs(nodatavalue*nodata_tolfrac_generic)
   
    do i=1,N_catf

       if (abs(tmp_obs(i)-nodatavalue) > tol) then  ! check for no-data-value
           
          obs_count = obs_count+1             ! augment observation counter 
          
          Observations(obs_count)%obs  = tmp_obs(i)
          
          ! check if std has been set already; if not, use default value
          ! (no-data-value for std is any negative value)
          
          if (tmp_std_obs(i) > .0) then
             
             Observations(obs_count)%obsvar = tmp_std_obs(i)**2
             
          else
             
             Observations(obs_count)%obsvar = this_obs_param%errstd**2
             
          end if
   
          Observations(obs_count)%tilenum = l2f(i)

          Observations(obs_count)%time    = tmp_time(i)

          Observations(obs_count)%lat     = tmp_lat(i)
          Observations(obs_count)%lon     = tmp_lon(i)
         
          Observations(obs_count)%species = this_obs_param%species 
          
          Observations(obs_count)%assim   = this_obs_param%assim .and. tmp_assim(i)
          
          Observations(obs_count)%fcst    = this_obs_param%nodata
          Observations(obs_count)%fcstvar = this_obs_param%nodata
          
          Observations(obs_count)%ana     = this_obs_param%nodata
          Observations(obs_count)%anavar  = this_obs_param%nodata
          
       end if
    end do
    
  end subroutine put_into_Observations
  
  
  ! *****************************************************************
  
  subroutine add_to_obslog(                                                            &
       date_time_string, obs_param_descr, subroutine_name, num_obs_string, file_name )
    
    implicit none
    
    character( *), intent(in) :: date_time_string    ! format: YYYYMMDD_HHMMSSz
    character( *), intent(in) :: obs_param_descr
    character( *), intent(in) :: subroutine_name
    character( *), intent(in) :: num_obs_string
    character(*), intent(in) :: file_name

    ! local variables

    character(2*len(file_name)+2) :: tmpfname

    integer :: ii, jj
    
    ! obslog file format (comma-separated values; CSV): 
    !
    !  analysis time, obs species descriptor, subroutine name, obs_count, file name

    ! quote filenames containing CSV delimiters, quotes, or whitespace
    ! (H SAF filenames contain commas); double any embedded quotes

    tmpfname = file_name

    if (scan(trim(file_name), ', "' // achar(9) // achar(10) // achar(13)) > 0) then

       tmpfname = '"'
       jj = 1

       do ii=1,len_trim(file_name)

          jj = jj+1
          tmpfname(jj:jj) = file_name(ii:ii)

          if (file_name(ii:ii) == '"') then
             jj = jj+1
             tmpfname(jj:jj) = '"'
          end if

       end do

       tmpfname(jj+1:jj+1) = '"'

    end if
    
    write (unitnum_obslog,'(500A)')           &
         date_time_string      // ', ' //     &
         trim(obs_param_descr) // ', ' //     &
         trim(subroutine_name) // ', ' //     &
         num_obs_string        // ', ' //     &
         trim(tmpfname)
    
  end subroutine add_to_obslog
  
  ! *****************************************************************
  
  subroutine get_tile_num_for_obs(N_catf, tile_coord_f,                        &
       obs2tile_grid_f, tile_grid_g_ESMF,                                      &
       N_tile_in_cell_ij, tile_num_in_cell_ij, N_latlon, lat, lon,             &
       this_obs_param,                                                         &
       tile_num,                                                               &
       shift_lat, shift_lon )
    
    ! find one tile for each obs that "administers" the obs 
    !
    ! designed to work only for a vector of obs from a *single* species
    ! (to be called from within obs readers)
    !
    ! - reichle, 2015/02/20
    !
    ! added input tile_grid_g_ESMF (ESMF grid of cube-sphere tile space), see get_tile_num_from_latlon()
    ! - amfox, 9 Nov 2026
    
    implicit none
    
    integer,                                             intent(in)  :: N_catf, N_latlon
    
    type(tile_coord_type), dimension(:),                 pointer     :: tile_coord_f ! input
    
    type(grid_def_type),                                 intent(in)  :: obs2tile_grid_f    

    type(ESMF_Grid),                                     intent(in)  :: tile_grid_g_ESMF  ! needed for obs-to-tile mapping in cube-sphere tile space
    
    integer, dimension(obs2tile_grid_f%N_lon,obs2tile_grid_f%N_lat), intent(in)  :: N_tile_in_cell_ij
    
    integer, dimension(:,:,:),                           pointer     :: tile_num_in_cell_ij ! input
    
    real,    dimension(N_latlon),                        intent(in)  :: lat, lon

    type(obs_param_type),                                intent(in)  :: this_obs_param
    
    integer, dimension(N_latlon),                        intent(out) :: tile_num
    
    real,                                     optional,  intent(in)  :: shift_lat
    real,                                     optional,  intent(in)  :: shift_lon

    ! ------------------------
    
    ! local variables
    
    real,    dimension(N_latlon) :: max_dist_x  ! vector [deg]
    real                         :: max_dist_y  ! scalar [deg]
    
    character(len=*), parameter  :: Iam = 'get_tile_num_for_obs'
    
    real,    dimension(N_latlon) :: tmp_lon, tmp_lat
    
    ! -----------------------------------------------------------------------------
    !
    ! get "max_dist" in deg lat/lon from field-of-view (FOV) 
    !
    ! "max_dist" = Maximum distance allowed between obs lat/lon and tile com_lat/com_lon
    ! when searching for a tile to which the obs will be assigned.
    !
    ! NOTE: Subroutine get_tile_num_from_latlon() computes distances in Minkowski norm.
    
    if     ( trim(this_obs_param%FOV_units)=='deg' ) then
       
       max_dist_y = this_obs_param%FOV
       max_dist_x = this_obs_param%FOV
       
    elseif ( trim(this_obs_param%FOV_units)=='km'  ) then

       ! convert from [km] (FOV) to [deg] (max_dist_*)
       
       call dist_km2deg( this_obs_param%FOV, N_latlon, lat, max_dist_x, max_dist_y )
       
    else
       
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'unknown FOV_units')
       
    end if
    
    if (max_dist_y<0. .or. any(max_dist_x<0.))  &
         call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'encountered negative max_dist')

    
    ! SMAP 36 km EASE grid readers require special accommodation:
    !
    ! temporarily shift lat/lon of obs for computation of nearest tile to
    ! avoid ambiguous assignment of M09 model tile within M36 obs grid cell
    ! (center of M36 grid cell is equidistant from at least two M09 model 
    !  tiles) -- reichle, 23 Aug 2013
    
    tmp_lat = lat
    tmp_lon = lon
    
    if (present(shift_lat))  tmp_lat = tmp_lat + shift_lat
    if (present(shift_lon))  tmp_lon = tmp_lon + shift_lon

    
    ! find tile numbers

    call get_tile_num_from_latlon(N_catf, tile_coord_f,           &
         obs2tile_grid_f, tile_grid_g_ESMF,                       &
         N_tile_in_cell_ij, tile_num_in_cell_ij,                  &
         N_latlon, tmp_lat, tmp_lon,                              &
         tile_num, max_dist_x, max_dist_y )

    
  end subroutine get_tile_num_for_obs

  ! *****************************************************************

  subroutine thin_min_dist( N_obs, lat, lon, min_dist_km, keep, N_keep )

    ! thin obs to a minimum distance between kept obs
    !
    ! Obs are visited in the given order.  An obs is kept unless it is closer
    ! than min_dist_km to an obs that was kept earlier.  Hence no two kept obs
    ! are closer than min_dist_km, and the result is deterministic.
    !
    ! Distances are in [deg] lat/lon, as for the field-of-view (FOV) of the obs
    ! (see get_tile_num_for_obs() and get_obs_pred()):  min_dist_km is converted
    ! with dist_km2deg() into r_y (scalar) and r_x (depends on latitude), and an
    ! obs is too close to a kept obs if (dlon/r_x)**2 + (dlat/r_y)**2 < 1, the
    ! normalized square distance of get_tile_num_in_ellipse().
    ! The dateline is ignored (as in get_tile_num_in_ellipse()).
    !
    ! Kept obs are stored in "buckets" of a regular lat/lon grid with cells of
    ! 0.5*r_y x 0.5*r_y [deg], so that only the kept obs in nearby buckets need to
    ! be checked.  Any two obs in the same bucket are too close, so each bucket
    ! holds at most one kept obs.
    !
    ! Unlike SMAP L1C_TB_E obs (see "L1CE_thinning" in read_obs_SMAP_halforbit_Tb()),
    ! H SAF obs cannot be thinned via their grid indices because the indices
    ! (location_id) of the Fibonacci grid are not arranged in lat/lon rows and
    ! columns, so that thinning via the indices does not give a uniform spacing.
    !
    ! amfox, 9 Oct 2026

    implicit none

    integer,                   intent(in)  :: N_obs
    real,    dimension(N_obs), intent(in)  :: lat, lon         ! [deg]
    real,                      intent(in)  :: min_dist_km      ! [km]
    logical, dimension(N_obs), intent(out) :: keep
    integer,                   intent(out) :: N_keep

    ! local variables

    real    :: r_y, d_bkt, dx, dy
    integer :: N_lon_bkt, N_lat_bkt, kk, mm, ii, jj, i_ind, j_ind, di

    real,    dimension(:),   allocatable :: r_x
    integer, dimension(:,:), allocatable :: head

    ! -----------------------------------------------------

    keep   = .true.
    N_keep = N_obs

    if (N_obs < 2 .or. min_dist_km <= 0.) return

    ! convert min_dist_km to [deg]

    allocate(r_x(N_obs))

    call dist_km2deg( min_dist_km, N_obs, lat, r_x, r_y )

    ! buckets of width d_bkt=0.5*r_y: two obs in the same bucket have
    ! (dlon/r_x)**2 + (dlat/r_y)**2 <= 0.5 and are therefore too close, so each
    ! bucket holds at most one kept obs (head(i,j), 0 = none); obs closer than
    ! min_dist_km are at most 2 buckets apart in latitude (because |dlat|<r_y)
    ! and at most ceiling(r_x/d_bkt) buckets apart in longitude.  Search one
    ! extra bucket in each direction to allow for roundoff in bucket indices.

    d_bkt     = 0.5*r_y

    N_lon_bkt = ceiling( 360./d_bkt )
    N_lat_bkt = ceiling( 180./d_bkt )

    allocate(head(N_lon_bkt,N_lat_bkt))

    head   = 0               ! initialize array to 0

    ! always keep obs 1, add into bucket (head) and update N_keep acccordingly

    i_ind = min( N_lon_bkt, max( 1, floor( (lon(1)+180.)/d_bkt ) + 1 ))
    j_ind = min( N_lat_bkt, max( 1, floor( (lat(1)+ 90.)/d_bkt ) + 1 ))

    head(i_ind,j_ind) = 1

    N_keep            = 1

    ! loop starts with obs 2

    do kk=2,N_obs

       ! bucket of obs kk

       i_ind = min( N_lon_bkt, max( 1, floor( (lon(kk)+180.)/d_bkt ) + 1 ))
       j_ind = min( N_lat_bkt, max( 1, floor( (lat(kk)+ 90.)/d_bkt ) + 1 ))

       ! determine longitude search distance in units of grid cells

       if (r_x(kk) < 360.) then
          di = ceiling( r_x(kk)/d_bkt ) + 1
       else
          di = N_lon_bkt              ! near the poles
       end if

       ! check kept obs in nearby buckets

       lat_loop: do jj=max(1,j_ind-3),min(N_lat_bkt,j_ind+3)

          lon_loop: do ii=max(1,i_ind-di),min(N_lon_bkt,i_ind+di)   ! range depends on latitude

             mm = head(ii,jj)

             if (mm>0) then

                dx = (lon(mm) - lon(kk)) / r_x(kk)
                dy = (lat(mm) - lat(kk)) / r_y

                if (dx**2 + dy**2 < 1.) then

                   keep(kk) = .false.

                   exit lat_loop

                end if
             end if

          end do lon_loop
       end do lat_loop

       if (keep(kk)) then

          ! keep obs kk and add it to its bucket

          N_keep = N_keep + 1

          head(i_ind,j_ind) = kk

       end if

    end do

    deallocate(r_x, head)

  end subroutine thin_min_dist

  ! *****************************************************************

end module clsm_ensupd_read_obs

#if 0

! test programs

program test

  use clsm_ensupd_read_obs
  
  implicit none
  
  integer, parameter :: N_files = 3

  character(200), parameter :: fpath = &
       '/land/l_data/AMSR/data/AMSR_E_L2_Land_V001/2002/M09/'
  character(37), dimension(N_files), parameter :: fname = (/ &
       'AMSR_E_L2_Land_B01_200209050129_A.hdf', &
       'AMSR_E_L2_Land_B01_200209091008_D.hdf', &
       'AMSR_E_L2_Land_B01_200209092002_D.hdf' /)
  
  integer :: N_data
  
  real, dimension(:), pointer :: lon, lat, ae_l2_sm
  
  character(300), dimension(N_files) :: infiles
  
  integer :: i
  
  do i=1,N_files
     
     infiles(i) = trim(fpath) // trim(fname(i))
     
  end do
  
  call read_ae_l2_sm_hdf(N_files, infiles, N_data, lon, lat, ae_l2_sm )
  
  write (*,*) 'N_data = ', N_data
  
  do i=1,3
     write (*,*) i, lon(i), lat(i), ae_l2_sm(i)
  end do
  
  do i=N_data-2,N_data
     write (*,*) i, lon(i), lat(i), ae_l2_sm(i)
  end do
  
end program test

#endif

! *******  EOF *************************************************************
