
module preprocess_ldas_routines

  ! collection of subroutines and functions needed for GEOSldas pre-processing
  !
  ! The *.F90 module i was created as follows:
  !
  !  1.) git mv preprocess_ldas.F90 preprocess_ldas_routines.F90   (for best possible git diff)
  !  2.) removed main program from file and put into new file preprocess_ldas.F90
  !  3.) moved additional helper subroutines and functions to here:
  !      - LDAS_read_til_file()                  [from LDAS_TileCoordRoutines.F90]
  !      - read_grid_elev()                      [from LDAS_TileCoordRoutines.F90]
  !      - fix_dateline_bug_in_tilecoord()       [from LDAS_TileCoordRoutines.F90]
  !      - read_catchment_def()                  [from LDAS_TileCoordRoutines.F90]
  !      - is_cat_in_box()                       [from LDAS_TileCoordRoutines.F90]
  !      - domain_setup()                        [from LDAS_ensdrv_init_routines.F90]
  !      - read_exclude_or_includelist()         [from LDAS_ensdrv_init_routines.F90]
  !      - read_cat_param()                      [from LDAS_ensdrv_init_routines.F90]
  !      - is_in_list()                          [from LDAS_ensdrv_functions.F90]
  !      - is_in_domain()                        [from LDAS_ensdrv_functions.F90]
  !      - word_count()                          [from LDAS_ensdrv_functions.F90]
  !      - open_land_param_file()                [from LDAS_ensdrv_functions.F90]
  !
  ! Domains:
  !
  !    g = *g*lobal  domain         : list of tiles defined in tile file from boundary conditions
  !    r = *r*estart domain         : list of tiles included in restart file(s)
  !    f = *f*ull simulation domain : list of tiles included in simulation domain
  !                                   ("full" domain as opposed to a "local" subdomain assigned to a given processor)
  !
  !    The simulation and restart domains can be subsets of the global domain ("zoom-in"), 
  !      as long as the simulation domain is a subset of the restart domain.
  !
  ! Mapping between domains: 
  !
  !    r2g : restart    domain to global  domain 
  !    f2r : simulation domain to restart domain
  !    f2g : simulation domain to global  domain, f2g = r2g(f2r) 
  !
  ! Number of tiles:
  !
  !    N_tiles_[g,r,f]      : number of        tiles included in [g,r,f] domain (across all tile types)
  !    N_tiles_land_[g,r,f] : number of *land* tiles included in [g,r,f] domain
  !
  ! ----------------------------------------------------------
  
  use netcdf
  
  use MAPL
  
  use MAPL_BaseMod,                    ONLY:   &
       NTYPS  => MAPL_NumVegTypes,             &
       MAPL_Land
  
  use MAPL_ConstantsMod,               ONLY:   &
       MAPL_RADIUS                                    ! Earth radius
  
  use LDAS_ensdrv_Globals,             ONLY:   &
       logit,                                  &
       logunit,                                &
       nodata_generic,                         &
       nodata_tol_generic
  
  use LDAS_TileCoordType,              ONLY:   &
       tile_coord_type,                        &
       grid_def_type,                          &
       operator (==),                          &
       io_grid_def_type
  
  use LDAS_TileCoordRoutines,          ONLY:   &
       LDAS_create_grid_g,                     &
       get_minExtent_grid,                     &
       io_domain_files
  
  use nr_ran2_gasdev,                  ONLY:   &
       NRANDSEED
  
  use LDAS_DateTimeMod,                ONLY:   &
       date_time_type
  
  use force_and_cat_progn_pert_types,  ONLY:   &
       N_progn_pert_max,                       &
       N_force_pert_max
  
  use catch_types,                     ONLY:   &
       cat_param_type

  use catch_constants,                 ONLY:   &
       N_gt   => CATCH_N_GT 

  use LDAS_ensdrv_functions,           ONLY:   &
       get_io_filename
  
  use LDAS_ExceptionsMod,              ONLY:   &
       ldas_abort,                             &
       LDAS_GENERIC_ERROR
  
  use gFTL_StringVector
  
  use pFIO
  
  implicit none

  private

  public :: create_mapping
  public :: createZoominTilefile
  public :: createZoominBC
  public :: createZoominRestart
  public :: createZoominVegRestart
  public :: correctEase
  public :: optimize_latlon
  public :: optimize_latlon_2d
  public :: convert_pert_rst

  character(10), private :: tmpstring10
  character(40), private :: tmpstring40
  
  ! GEOSldas allows for non-global simulations and repeated "zooming" of 
  ! the domain, while MAPL generally assumes a complete (global) tile space.
  ! By adding the integer ExcludeFromDomain to the original MAPL_* tile 
  ! type for all tiles that should be excluded from the simulation domain, we 
  ! can work with global tile files (i.e., use MAPL tools) and also maintain
  ! the non-global domain unctionality of GEOSldas.
  
  integer, parameter :: ExcludeFromDomain = 1000  ! for tiles to be excluded from the simulation domain, this number is added to tile type
  
contains
  
  ! ********************************************************************

  subroutine create_mapping( orig_tile, domain_def, out_path, catch_def_file, exp_id, ymdhm, SURFLAY, mapping_file, types)
    
    character(*), intent(in)  :: orig_tile
    character(*), intent(in)  :: domain_def
    character(*), intent(in)  :: out_path
    character(*), intent(in)  :: catch_def_file
    character(*), intent(in)  :: exp_id
    character(*), intent(in)  :: ymdhm
    character(*), intent(in)  :: SURFLAY
    character(*), intent(in)  :: mapping_file
    
    integer, dimension(:), optional, intent(in) :: types
    
    ! ----------------------------------------------------
    
    real               :: minlon,maxlon,minlat,maxlat
    character(len=512 ):: exclude_file,include_file
    character(len=512 ):: bcs_path
    logical            :: file_exist
    logical            :: d_exist,c_exist
    
    type(grid_def_type)                              :: tile_grid_g,tile_grid_f
    type(tile_coord_type), dimension(:), pointer     :: tile_coord_r => null()
    type(tile_coord_type), dimension(:), pointer     :: tile_coord_f => null()
    integer,               dimension(:), pointer     :: f2r => null()
    integer,               dimension(:), pointer     :: r2g => null() ! restart domain to global
    integer                                          :: N_tiles_land_g, N_types, n, n1, N_tiles_land_f
    integer,               dimension(:), allocatable :: tile_types
    integer,               dimension(:), allocatable :: N_tiles_r, N_tiles_f 
    type(cat_param_type),  dimension(:), allocatable :: cp
    real                                             :: dzsf
    
    namelist / domain_inputs /                             &
         minlon, maxlon,minlat,maxlat,                     &
         exclude_file,include_file
    
    inquire(file=trim(orig_tile),exist=file_exist)
    if( .not. file_exist) stop ("original tile file does not exist")
    
    inquire(file=trim(domain_def),exist=d_exist)
    if( .not. d_exist) then
       print*, "domain definition file does not exist", trim(domain_def)
    endif
    
    inquire(file=trim(catch_def_file),exist=c_exist)
    if( .not. c_exist) then
       print*,"catchment [land tile supplemental] definition file does not exist:" , trim(catch_def_file)
    endif

    if (present(types)) then
      ! reorder tile types so it matches the tile file (first LAND then LAKE then LANDICE)
      allocate(tile_types(size(types)))
      n = 1
      if (any(types == MAPL_LAND)) then
         tile_types(n) = MAPL_LAND
         n = n+1
      endif
      if (any(types == MAPL_LAKE)) then
         tile_types(n) = MAPL_LAKE
         n = n+1
      endif
      if (any(types == MAPL_LANDICE)) then
         tile_types(n) = MAPL_LANDICE
      endif
    else
      tile_types = [MAPL_LAND]
    endif
    
    call LDAS_read_til_file( orig_tile, catch_def_file, tile_grid_g, tile_coord_r, r2g, N_tiles_land_g, tile_types)
    
    ! include and exclude files are absolute
    if(d_exist) then
       open (10, file=trim(domain_def), delim='apostrophe', action='read', status='old')
       read (10, nml= domain_inputs)
       close(10)
    else
       minlon = -180.
       maxlon =  180.
       minlat =  -90.
       maxlat =   90.
       exclude_file = ' '
       include_file = ' '
    endif
    
    call domain_setup(                                                &
         tile_coord_r,                                                &
         tile_grid_g,                                                 &
         ' ', exclude_file, ' ', include_file,                        &
         trim(out_path), 'exp_domain ', trim(exp_id),                 &
         minlon, minlat, maxlon, maxlat,                              &
         f2r, tile_coord_f,                                           &
         tile_grid_f)
   
    N_tiles_land_f  = count(tile_coord_f(:)%typ == MAPL_LAND)

    allocate(cp(N_tiles_land_f))
    
    read(SURFLAY,*) dzsf
    print*, "SURFLAY: ", dzsf
    n1 = index(catch_def_file,'/clsm/')
    bcs_path(1:n1-1) = catch_def_file(1:n1-1)
    call read_cat_param( N_tiles_land_g, N_tiles_land_f, tile_coord_f, dzsf, bcs_path(1:n1-1), bcs_path(1:n1-1),bcs_path(1:n1-1),  &
         cp )
    call write_cat_param(cp,N_tiles_land_f)

    N_types = size(tile_types)
    allocate(N_tiles_r(N_types), N_tiles_f(N_types))
    do n=1, N_types
       N_tiles_r(n)  = count(tile_coord_r%typ == tile_types(n))
       N_tiles_f(n)  = count(tile_coord_f%typ == tile_types(n))
    enddo

    if (any(N_tiles_r /= N_tiles_f)) then
       print*,"writing mapping file, N_types....", N_types
       open(40,file=mapping_file,form='formatted',action='write')
       write(40,*)N_types
       write(40,*)tile_types
       write(40,*)N_tiles_r ! length N_types
       write(40,*)N_tiles_f ! length N_types
       write(40,*)f2r
       write(40,*)r2g
       close(40)
    else
       print*,"No mapping file is created"
    endif

    if (associated(f2r)) deallocate(f2r)
    if (associated(r2g)) deallocate(r2g)
    
  contains

    ! ********************************************************************
    
    logical function is_in_list(N_list, list, this_one)
      
      ! checks whether "this_one" is element of list
      
      ! reichle, 2 May 2003
      
      integer :: N_list, this_one
      integer, dimension(N_list) :: list
      
      integer :: n
      
      ! ------------------------------------
      
      is_in_list = .false.
      
      do n=1,N_list
         
         if (list(n)==this_one) then
            is_in_list = .true.
            exit
         end if
      end do
      
    end function is_in_list
    
    ! ******************************************************************
    
    logical function is_in_domain(                                               &
         this_cat_exclude, this_cat_include, this_cat_in_box )
      
      ! determine whether tile is in domain
      !
      ! The domain is set up using (if present) an "ExcludeList" of tiles 
      ! to be excluded, an "IncludeList" (if present) of tiles to be included,
      ! and the bounding box of a rectangular "zoomed" area (as specified
      ! in the "exeinp" file used in ldas_setup). 
      !
      ! order of precedence:
      !  1. exclude tiles on ExcludeList
      !  2. include tiles on IncludeList or tiles within rectangular domain
      ! (i.e., tiles in ExcludeList are *always* excluded)    
      !
      ! reichle, 7 May 2003
      ! reichle, 9 May 2005 - redesign (no more continents)
      !
      ! ----------------------------------------------------------------
      
      logical :: this_cat_include, this_cat_exclude, this_cat_in_box
      
      is_in_domain = .false.
      
      ! if tile is NOT in ExcludeList 
      
      if (.not. this_cat_exclude)  then     
         
         ! if tile is within bounding box OR in IncludeList
         
         if ((this_cat_in_box) .or. (this_cat_include)) then
            
            is_in_domain = .true.
            
         end if
      end if
      
    end function is_in_domain
    
    ! *******************************************************************
    
    logical function is_cat_in_box(                                &
         this_minlon, this_minlat, this_maxlon, this_maxlat,       &
         minlon, minlat, maxlon, maxlat        )
      
      ! determine whether tile is within bounding box - reichle, 7 May 2003
      
      real :: this_minlon, this_minlat, this_maxlon, this_maxlat
      real :: minlon, minlat, maxlon, maxlat
      
      if ( (this_minlon >= minlon) .and.        &
           (this_maxlon <= maxlon) .and.        &
           (this_minlat >= minlat) .and.        & 
           (this_maxlat <= maxlat)       )    then
         is_cat_in_box = .true. 
      else
         is_cat_in_box = .false.
      end if
      
    end function is_cat_in_box

    ! ********************************************************************
    
    subroutine domain_setup(                                             &
         tile_coord_r,                                                   &
         tile_grid_g,                                                    &
         exclude_path, exclude_file, include_path, include_file,         &
         work_path, exp_domain, exp_id,                                  &
         minlon, minlat, maxlon, maxlat,                                 &
         f2r, tile_coord_f, tile_grid_f )
      
      ! Set up modeling domain and determine index vectors mapping from the
      ! domain to global tile space.
      ! Determine actual bounding box for domain.
      ! Also return tile_coord for domain and tile_grid_d for domain.
      !
      ! -----------------------
      !
      ! The domain is set up using (if present) an "ExcludeList" of tiles 
      ! to be excluded, an "IncludeList" (if present) of tiles to be included,
      ! and the bounding box of a rectangular "zoomed" area (as specified
      ! in the "exeinp" file used in ldas_setup). 
      !
      ! order of precedence:
      !  1. exclude tiles in ExcludeList
      !  2. include tiles in IncludeList or tiles within rectangular domain
      ! (i.e., tiles in ExcludeList are *always* excluded)
      !
      ! input: 
      !
      ! input/output:
      !  tile_grid_g :        def of global tile definition grid
      !  minlon, maxlon, etc: coordinates of bounding box of domain units as 
      !                        in tile_coord file, that is longitude -180:180, 
      !                        latitude -90:90
      !
      ! output:
      !  f2r          = index mapping from (full) simulation domain to restart domain
      !  tile_coord_d = tile_coord vector for domain 
      !  tile_grid_d  = def of smallest subgrid of global tile_grid_g that contains
      !                  all tiles (or tiles) in the domain (tile_grid_d%i_offg, 
      !                  tile_grid_d%j_offg are offsets in indices between tile_grid_g
      !                  and tile_grid_d)
      !
      ! - reichle, May  7, 2003
      ! - reichle, Nov  7, 2003 - computation of bounding box of actual domain
      ! - reichle, Jul 20, 2004 - fixed initialization of min_min_lon etc 
      ! - reichle, May 11, 2005 - minor output path changes for redesign
      ! - reichle, May 16, 2005 - add output of tile_grid_d
      ! - reichle, Aug 18, 2005 - reinstated minlon, maxlon, minlat, maxlat
      ! - reichle, Jul 23, 2010 - major overhaul
      !
      ! ----------------------------------------------------------
      
      type(tile_coord_type), dimension(:), pointer :: tile_coord_r ! input
      type(grid_def_type),   intent(in)            :: tile_grid_g
      
      character(*),          intent(in)            :: exclude_path, include_path
      character(*),          intent(in)            :: exclude_file, include_file
      
      character(*),          intent(in)            :: work_path
      
      character(*),          intent(in)            :: exp_domain, exp_id
      
      real,                  intent(in)            :: minlon, minlat  ! from nml inputs
      real,                  intent(in)            :: maxlon, maxlat  ! from nml inputs
      
      integer,               dimension(:), pointer :: f2r             ! output
      
      type(tile_coord_type), dimension(:), pointer :: tile_coord_f    ! output
      
      type(grid_def_type),   intent(out)           :: tile_grid_f

      ! locals 
      
      integer :: n, this_tileid, N_exclude, N_include, indomain, rc, n_tiles_r, n_tiles_f
      
      integer, dimension(:), allocatable :: ExcludeList, IncludeList
      
      real :: this_minlon, this_minlat, this_maxlon, this_maxlat
      
      logical :: this_tile_exclude, this_tile_include, this_cat_in_box
      
      integer :: this_i_indg, this_j_indg
      
      type(grid_def_type) :: tmp_grid_def
      logical             :: c3_tile_space 
      character(512)      :: fname
      
      character(len=*), parameter :: Iam = 'domain_setup'
      character(len=400) :: err_msg
      integer, allocatable, dimension(:):: tile_types, tmp_f2r

      ! ------------------------------------------------------------
      
      if (logit) write (logunit,*) 'Setting up domain: '
      if (logit) write (logunit,*)
      
      ! ------------------------------------------------------------
      !
      ! try reading *domain.txt, *tilecoord.txt, and *tilegrids.txt files 
      
      call io_domain_files( 'r', work_path, exp_id, &
           n_tiles_f, f2r, tile_coord_f, tmp_grid_def, tile_grid_f, rc )
      
      if (rc==0) then        ! read was successful
         
         ! minimal consistency check 
         
         if  (.not. tile_grid_g==tmp_grid_def) then
            err_msg = 'existing domain files inconsistent with ' // &
                 'global tile_grid_g from tile_coord_file'
            call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
         end if
         
         write (logunit,*) 'Domain successfully defined from existing files above.'
         write (logunit,*)
         
      else           
         
         print*, "Creating domain..., reading IncludeList and ExludeList if present..." 
         ! ------------------------------------------------------------
         !
         ! load ExcludeList: tiles listed in this file will *always* be excluded
         
         fname = trim(exclude_path) // '/' // trim(exclude_file)
          
         call read_exclude_or_includelist(fname, ExcludeList) 
         
         ! load IncludeList: tiles listed in this file will be included
         ! (unless excluded via ExcludeList)
         
         fname = trim(include_path) // '/' // trim(include_file)
         
         call read_exclude_or_includelist(fname, IncludeList) 
         ! -----------------
         !
         ! find and count tiles that are in the domain
         
         c3_tile_space = (index(tile_grid_g%gridtype,"c3")/=0)
         
         indomain    = 0     ! initialize

         n_tiles_r = size(tile_coord_r)
         allocate(tmp_f2r(n_tiles_r))
         do n=1,n_tiles_r
            
            this_tileid  = tile_coord_r(n)%tile_id

            if( .not. c3_tile_space .and. tile_coord_r(n)%typ == MAPL_LAND) then
               this_minlon  = tile_coord_r(n)%min_lon
               this_minlat  = tile_coord_r(n)%min_lat
               this_maxlon  = tile_coord_r(n)%max_lon
               this_maxlat  = tile_coord_r(n)%max_lat
            else ! c3 grid can straddle the lat-lon
                 ! WY Note: not sure if it is right
               this_minlon  = tile_coord_r(n)%com_lon
               this_minlat  = tile_coord_r(n)%com_lat
               this_maxlon  = tile_coord_r(n)%com_lon
               this_maxlat  = tile_coord_r(n)%com_lat
            endif
            
            N_exclude = size(ExcludeList) 
            N_include = size(IncludeList) 
            this_tile_exclude = is_in_list( N_exclude, ExcludeList(1:N_exclude), this_tileid )
            this_tile_include = is_in_list( N_include, IncludeList(1:N_include), this_tileid )
            
            this_cat_in_box =                                                     &
                 is_cat_in_box(this_minlon,this_minlat,this_maxlon,this_maxlat,   &
                 minlon, minlat, maxlon, maxlat        )
            
            if (is_in_domain(                                                     &
                 this_tile_exclude, this_tile_include, this_cat_in_box ))  then
               
               indomain = indomain + 1
               tmp_f2r(indomain) = n
               
            end if
            
         end do
         
         n_tiles_f    = indomain
         
         if (n_tiles_f .eq. 0) then
            err_msg = 'No tiles found in domain'
            call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
         else
            if (logit) then
               write (logunit,*) 'Number of tiles in domain = ', n_tiles_f 
               write (logunit,*)
            end if
         end if
         
         ! -------------------------------------------------------------------
         !
         ! assemble f2r, tile_coord, tile_grid_d
         
         allocate(f2r(         n_tiles_f))
         allocate(tile_coord_f(n_tiles_f))
         
         f2r(1:n_tiles_f) = tmp_f2r(1:n_tiles_f)
         tile_coord_f    = tile_coord_r(f2r)
         
         ! finalize extent of actual domain:
         !  determine smallest subgrid of tile_grid_d that contains all
         !  tiles in domain
         
         tile_grid_f = get_minExtent_grid( n_tiles_f, tile_coord_f%i_indg, tile_coord_f%j_indg,        &
              tile_coord_f%min_lon, tile_coord_f%min_lat, tile_coord_f%max_lon, tile_coord_f%max_lat,  &
              tile_grid_g) 
         
         ! output domain files
         
         tmp_grid_def = tile_grid_g  ! cannot use intent(in) tile_grid_g w/ io_domain_files
         
         call io_domain_files( 'w', work_path, exp_id, &
              n_tiles_f, f2r, tile_coord_f, tmp_grid_def, tile_grid_f, rc )
         
      end if   ! domain/tilecoord/tilegrids files exist
      
      ! output extent of domain and tile_grid_f to logunit
      
      if (logit) write (logunit,*) 'Actual extent of domain grid:'
      if (logit) write (logunit,*) 'min lon = ', tile_grid_f%ll_lon
      if (logit) write (logunit,*) 'max lon = ', tile_grid_f%ur_lon
      if (logit) write (logunit,*) 'min lat = ', tile_grid_f%ll_lat
      if (logit) write (logunit,*) 'max lat = ', tile_grid_f%ur_lat
      if (logit) write (logunit,*) 
      
      tmpstring40 = 'tile_grid_d'
      
      if (logit) call io_grid_def_type('w', logunit, tile_grid_f, tmpstring40)

      print*, "Done with " // trim(Iam)

    end subroutine domain_setup
    
    ! *************************************************************************
    
    subroutine read_exclude_or_includelist( fname, MyList) 
      
      ! read numbers/IDs of tiles in MyList (ExcludeList or IncludeList)
      !
      ! format of MyList file: ASCII list of tile IDs
      !
      ! N_list = number of tiles in MyList
      !
      ! reichle, 2 May 2003
      !
      ! --------------------------------------------------------------
      
      character(*), intent(in)  :: fname
      integer, dimension(:), allocatable, intent(out) :: MyList
      
      ! locals
      
      integer :: istat, i, N_list
      
      logical :: file_exists
      
      character(len=*), parameter :: Iam = 'read_exclude_or_includelist'
      character(len=400) :: err_msg
      
      ! -----------------------------------------------------------
      
      N_list = 0
      
      inquire( file=fname, exist=file_exists)
      
      if (file_exists) then
         N_list = 0
         OPEN (10, file = fname)
         if (logit) write (logunit,*) &
               'reading ExcludeList or IncludeList from ', trim(fname)
         if (logit) write (logunit,*) 
         DO
           READ(10,*,iostat=istat)
           IF (istat/=0) EXIT
           N_list = N_list+1
         END DO
         CLOSE (10)

         if (allocated(MyList)) deallocate(MyList)
         allocate(MyList(N_List))

         open(10, file=fname, form='formatted', action='read', &
              status='old', iostat=istat)
         
         if (istat==0) then
            do i = 1, N_list
               read(10,*,iostat=istat) MyList(i)
            end do
            close(10,status='keep')
         else
            
            if (logit) write (logunit,*) &
                 'could not open ExcludeList or IncludeList file ', trim(fname)
            
         end if
         
      else
         if (allocated(MyList)) deallocate(MyList)
         allocate(MyList(0))
         
         if (logit) write (logunit,*) &
              'ExcludeList or IncludeList file does not exist: ', trim(fname)
          
      end if
      
      if (logit) write (logunit,*) 
      
    end subroutine read_exclude_or_includelist
    
    ! ****************************************************************
    
    integer function word_count( mystring )
      
      ! count number of words in "mystring" (delimited by space)
      !
      ! - reichle, 31 Mar 2015
      
      character(len=*) :: mystring
      
      integer :: N_words, N_string, ii
      
      logical :: current_is_space, next_is_space
      
      N_words = 0
      
      current_is_space = (mystring(1:1)==' ')
      
      if (.not. current_is_space)  N_words = N_words + 1
      
      do ii=2,len(mystring)
         
         next_is_space = (mystring(ii:ii)==' ')
         
         if (current_is_space .and. .not. next_is_space)  N_words = N_words + 1
         
         current_is_space = next_is_space
         
      end do
      
      word_count = N_words
      
    end function word_count
    
    ! ***********************************************************************
  
    integer function open_land_param_file( unitnumber, formatted_file, is_big_endian, &
         N_search_dir, fname, pathname, search_dir, ignore_stop )
      
      ! reichle, 13 Dec 2010
      ! reichle, 21 Oct 2011 - added optional output "istat" 
      ! reichle, 11 Dec 2013 - moved from "clsm_ensdrv_drv_routines.F90"
      !                         and converted to function
      
      ! try reading land or mwRTM parameter files from various sub-dirs for
      ! compatibility with old and new parameter directory structures
      
      ! fname      = file name (without path) of parameter file
      ! pathname   = path to parameter file
      ! search_dir = vector (length N_search_dir) of subdirectories to search 
      !               for file fname
      
      ! ignore_stop = optional input, if present and .true., skip call to "stop_it()" 
      
      integer                                  :: unitnumber, N_search_dir
      
      logical                                  :: formatted_file
      
      logical                                  :: is_big_endian
      
      character(*)                           :: fname
      
      character(*)                           :: pathname
      
      character(*), dimension(:)  :: search_dir
      
      logical,        optional                 :: ignore_stop
      
      ! local variables
      
      character(len=512) :: filename
      
      integer :: i, istat
      
      logical :: ignore_stop_tmp
      
      character(len=*), parameter :: Iam = 'open_land_param_file'
      character(len=400) :: err_msg
      
      ! ------------------------------------------------------------------
      !
      ! try opening file

      do i=1,N_search_dir
         
         filename = trim(pathname) // '/' // trim(search_dir(i)) // '/' // trim(fname)
         
         if (formatted_file) then
            
            open(unitnumber, file=filename, form='formatted',           &
                 action='read', status='old', iostat=istat)
            
         else
            
            if (is_big_endian) then
               
               open(unitnumber, file=filename, form='unformatted',      &
                    convert='big_endian',                               &
                    action='read', status='old', iostat=istat)
               
            else
               
               open(unitnumber, file=filename, form='unformatted',      &
                    convert='little_endian',                            &
                    action='read', status='old', iostat=istat)
               
            end if
            
         end if
         
         if (istat==0) exit  ! exit loop when first successful
         
      end do
      
      ! report back opened filename or stop (unless requested otherwise)
      
      if (istat==0) then
         
         if (logit) write (logunit,'(400A)') 'Reading from: ' // trim(filename)     
         
      else
         
         if (logit) then
            
            write (logunit,*) 'Cannot find file ', trim(fname), ' in: '
            
            do i=1,N_search_dir
               write (logunit,*) trim(pathname) // '/' // trim(search_dir(i))
            end do
            
         end if
         
         ! figure out whether to stop 
         
         ignore_stop_tmp = .false.  ! default: stop if file not opened successfully
         
         if (present(ignore_stop))  ignore_stop_tmp = ignore_stop
         
         if (.not. ignore_stop_tmp)  then
            err_msg = 'ERROR opening file'
            call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
         end if
         
      end if
      
      if (logit) write (logunit,*) 
      
      open_land_param_file = istat
      
    end function open_land_param_file
    
    ! *****************************************************************************************
    
    subroutine read_cat_param(                                                                &
         N_tiles_land_g, N_tiles_land_f, tile_coord_f, dzsf, veg_path, soil_path, top_path,   &
         cp )
      
      ! Reads soil properties and topographic parameters from global files 
      ! and extracts data for the (full) domain.
      !    
      ! Additional parameters are derived from the ones that have been read 
      ! from files.
      !
      !  cp = cat_param_f
      !
      ! reichle, 12 May 2003 
      ! reichle,  6 Jun 2005 - adapted to read "SiB2_V2" parameters 
      ! reichle,  5 Apr 2013 - removed alb_param_type fields "sc_albvr", "sc_albnr" 
      ! reichle, 25 Jul 2013 - removed LAI, GRN, and albedo inputs, renamed subroutine
      !                        from "read_land_parameters()" to "read_cat_param()"
      ! reichle, 16 Nov 2015 - read static (JPL) veg height from boundary condition file
      ! reichle, 14 Jul 2020 - work around for new "peat fraction" column in Icarus-NLv4 (ignore for now)
      ! 
      ! -------------------------------------------------------------------
      
      integer,                                          intent(in)  :: N_tiles_land_g, N_tiles_land_f
      
      type(tile_coord_type), dimension(:),      pointer             :: tile_coord_f ! intent(in)
      
      real,                                             intent(in)  :: dzsf
      
      character(*),                                     intent(in)  :: veg_path
      character(*),                                     intent(in)  :: soil_path
      character(*),                                     intent(in)  :: top_path
      
      type(cat_param_type),  dimension(N_tiles_land_f), intent(out) :: cp
      
      ! local variables
      
      integer, parameter :: N_search_dir_max =  5
      integer, parameter :: N_col_real_max   = 18  ! "v15" soil_param.dat had 22 columns (incl. first 4 columns with integers)
      
      character( 80) :: fname
      character(999) :: tmpstr999
      
      character(100), dimension(N_search_dir_max) :: search_dir
      
      integer :: n, k, m, dummy_int, dummy_int2, istat, N_search_dir, N_col, gid
      
      integer, dimension(N_tiles_land_g)                :: tmpint, tmpint2, tmptileid
      
      real,    dimension(N_tiles_land_g,N_col_real_max) :: tmpreal
      
      real    :: dummy_real, dummy_real2, z_in_m, term1, term2
      
      logical :: dummy_logical
      
      character(len=*), parameter                 :: Iam = 'read_cat_param'
      character(len=400)                          :: err_msg
 
      real,    dimension(NTYPS)                   :: VGZ2
      
      ! legacy vegetation height look-up table (for backward compatibility)
      !
      DATA VGZ2 /35.0, 20.0, 17.0, 0.6, 0.5, 0.6/      ! Dorman and Sellers (1989)
      
      ! ---------------------------------------------------------------------
      
      if (logit) write (logunit,*) 'reading Catchment model parameters'
      if (logit) write (logunit,*)
      
      ! -----------------------------
      
      ! Vegetation class
      
      if (logit) write (logunit,*) 'Reading vegetation class and, if available, height'
      
      fname = '/mosaic_veg_typs_fracs'
      
      N_search_dir = 2         ! specify sub-dirs of veg_path to search for file "fname"
      
      search_dir(1) = 'clsm'
      search_dir(2) = 'VEGETATION-GSWP2'
      
      ! find out how many columns are in the (formatted) file
      
      istat = open_land_param_file(                                                 &
           10, .true., dummy_logical, N_search_dir, fname, trim(veg_path), search_dir)
      
      read(10,'(a)') tmpstr999    ! read first line
      
      close(10, status='keep')
      
      ! count words in first line (delimited by space)
      
      N_col = word_count( tmpstr999 )
      
      ! read parameters
      
      istat = open_land_param_file(                                                 &
           10, .true., dummy_logical, N_search_dir, fname, trim(veg_path), search_dir)
      
      tmptileid = 0
      
      tmpreal   = nodata_generic
      
      select case (N_col)
         
      case (6)
         
         ! legacy vegetation height from look-up table
         
         if (logit) write (logunit,*) 'Using vegetation height look-up table'
         
         do n=1,N_tiles_land_g
            
            read (10,*) tmptileid(n), dummy_int, tmpint(n)
            
         end do
         
         if ( (any(tmpint<1)) .or. (any(tmpint>NTYPS)) ) then
            
            err_msg = 'veg type (class) exceeds allowed min/max'
            call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
            
         end if
         
         do n=1,N_tiles_land_g
            
            tmpreal(n,1) = VGZ2( tmpint(n) )
            
         end do
         
         
      case (7,8)
         
         ! vegetation height from boundary condition file
         
         if (logit) write (logunit,*) 'reading vegetation height from file'
         
         do n=1,N_tiles_land_g
            
            ! 7-th column contains veg height in m
            ! 8-th column contains ASCAT z0 values (IGNORED for now, reichle, 31 Oct 2017)
            
            read (10,*) tmptileid(n), dummy_int, tmpint(n),         &
                 dummy_int2, dummy_real, dummy_real2, tmpreal(n,1)
            
         end do
         
      case default
         
         err_msg = 'unknown number of columns in ' // trim(fname)
         call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
         
      end select
      
      close (10,status='keep')
      
      if (logit) write (logunit,*) 'done reading'
      if (logit) write (logunit,*)

      do k=1,N_tiles_land_f
         
         ! this check works only for "SiB2_V2" and newer versions
         gid = tile_coord_f(k)%tile_id                               ! id of tile in *g*lobal tile file
         if (gid /=tmptileid(gid)) then
            err_msg = 'something wrong with veg parameters'
            call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
         end if
         
         cp(k)%vegcls  = tmpint(gid   )

         cp(k)%veghght = tmpreal(gid,1)
         
      end do
      
      ! -----------------------------------
      
      ! Soil parameters, surface layer time scales, and topographical parameters
      
      N_search_dir = 2         ! specify sub-dirs of path to search for file "fname"
      
      search_dir(1) = 'clsm'
      search_dir(2) = '.'
      
      ! ---------------------
      !
      ! Soil parameters
      
      if (logit) write (logunit,*) 'Reading soil parameters'
      
      fname = '/soil_param.dat'
      
      ! find out how many columns are in the (formatted) file
      
      istat = open_land_param_file(                                                 &
           10, .true., dummy_logical, N_search_dir, fname, soil_path, search_dir)
      
      read(10,'(a)') tmpstr999    ! read first line
      
      close(10, status='keep')
      
      ! count words in first line (delimited by space)
      
      N_col = word_count( tmpstr999 )
      
      ! read parameters
      
      istat = open_land_param_file(                                                 &
           10, .true., dummy_logical, N_search_dir, fname, soil_path, search_dir)
      
      tmptileid = 0
      
      tmpreal   = nodata_generic
      
      do n=1,N_tiles_land_g
         
         ! "SiB2_V2" version  
         
         read (10,*) tmptileid(n), dummy_int, tmpint(n), tmpint2(n), &
              (tmpreal(n,m), m=1,N_col-4)
         
      end do
      
      close (10,status='keep')
      
      if (logit) write (logunit,*) 'done reading'
      if (logit) write (logunit,*)
      
      do k=1,N_tiles_land_f
         gid = tile_coord_f(k)%tile_id 
         if (tile_coord_f(k)%tile_id/=tmptileid(gid)) then
            err_msg = 'something wrong with soil parameters'
            call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
         end if
         
         cp(k)%bee   = tmpreal(gid,1)
         cp(k)%psis  = tmpreal(gid,2)
         cp(k)%poros = tmpreal(gid,3)
         cp(k)%cond  = tmpreal(gid,4)
         cp(k)%wpwet = tmpreal(gid,5)
         cp(k)%dpth  = tmpreal(gid,6)
         
         cp(k)%soilcls30  = tmpint( gid)
         cp(k)%soilcls100 = tmpint2(gid)

      end do

      ! additional soil parameters from recent versions of "soil_param.dat"
      ! (eg. for use in calibration of the microwave radiative transfer model)
      ! - reichle,  1 Apr 2015
      
      select case (N_col)
         
      case (19,20)
         
         ! starting with "v16" (De Lannoy et al., 2014, doi:10.1002/2014MS000330),
         !  soil_param.dat has 19 columns
         
         ! "Icarus-NLv4" has 20 columns (new, last column is peat fraction, ignore for now)
         
         do k=1,N_tiles_land_f
            gid = tile_coord_f(k)%tile_id
            cp(k)%gravel30 = tmpreal(gid, 7)
            cp(k)%orgC30   = tmpreal(gid, 8)
            cp(k)%orgC     = tmpreal(gid, 9)
            cp(k)%sand30   = tmpreal(gid,10)
            cp(k)%clay30   = tmpreal(gid,11)
            cp(k)%sand     = tmpreal(gid,12)
            cp(k)%clay     = tmpreal(gid,13)
            cp(k)%wpwet30  = tmpreal(gid,14)
            cp(k)%poros30  = tmpreal(gid,15)
            
         end do
         
      case default
         
         do k=1,N_tiles_land_f
            
            cp(k)%gravel30 = nodata_generic
            cp(k)%orgC30   = nodata_generic
            cp(k)%orgC     = nodata_generic
            cp(k)%sand30   = nodata_generic
            cp(k)%clay30   = nodata_generic
            cp(k)%sand     = nodata_generic
            cp(k)%clay     = nodata_generic
            cp(k)%wpwet30  = nodata_generic
            cp(k)%poros30  = nodata_generic
            
         end do
         
      end select
      
      ! ------------------------------------
      
      ! Surface layer timescales
      
      if (logit) write (logunit,*) 'Reading surface layer timescales atau/btau'
      
      fname = '/tau_param.dat'
      
      istat = open_land_param_file(                                                 &
           10, .true., dummy_logical, N_search_dir, fname, soil_path, search_dir)
      
      tmptileid = 0
      
      tmpreal   = nodata_generic
      
      do n=1,N_tiles_land_g
         
         read (10,*) tmptileid(n), dummy_int, (tmpreal(n,m), m=1,4)
         
      end do
      
      close (10,status='keep')
      
      if (logit) write (logunit,*) 'done reading'
      if (logit) write (logunit,*)
      
      do k=1,N_tiles_land_f
         
         ! this check works only for "SiB2_V2" version
         gid = tile_coord_f(k)%tile_id
         if (tile_coord_f(k)%tile_id/=tmptileid(gid)) then
            err_msg = 'something wrong with tau parameters'
            call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
         end if
         
         ! select atau and btau depending on surface layer depth 
         
         if     (abs(dzsf-20.)<1e-4 ) then     ! use atau2, btau2
            
            cp(k)%atau = tmpreal(gid,1)
            cp(k)%btau = tmpreal(gid,2)
            
         elseif (abs(dzsf-50.)<1e-4 ) then     ! use atau5, btau5
            
            cp(k)%atau = tmpreal(gid,3)
            cp(k)%btau = tmpreal(gid,4)
            
         else
            
            err_msg = 'unknown value for dzsf'
            call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
            
         end if
         
      end do
      
      ! make sure atau and btau are not unphysical
      
      if (any(cp%atau<=0)) then
         err_msg = 'unphysical atau value(s)'
         call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
      end if
      if (any(cp%btau<=0)) then
         err_msg = 'unphysical btau value(s)'
         call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
      end if
      
      
      ! ------------------------------------
      
      ! Topographical parameters
      
      if (logit) write (logunit,*) 'Reading topo parameters (ar)'
      
      fname = '/ar.new'
      
      istat = open_land_param_file(                                                 &
           10, .true., dummy_logical, N_search_dir, fname, top_path, search_dir)
      
      tmptileid = 0
      
      tmpreal   = nodata_generic
      
      do n=1,N_tiles_land_g
         
         read (10,*) tmptileid(n), dummy_int, (tmpreal(n,m), m=1,12)
         
      end do
      
      close (10,status='keep')
      
      if (logit) write (logunit,*) 'done reading'
      if (logit) write (logunit,*)
      
      do k=1,N_tiles_land_f
         
         ! this check works only for "SiB2_V2" version
         gid = tile_coord_f(k)%tile_id 
         if (tile_coord_f(k)%tile_id/=tmptileid(gid)) then
            err_msg = 'something wrong with ar parameters'
            call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
         end if
         
         cp(k)%gnu   = tmpreal(gid,1)
         cp(k)%ars1  = tmpreal(gid,2)
         cp(k)%ars2  = tmpreal(gid,3)
         cp(k)%ars3  = tmpreal(gid,4)
         cp(k)%ara1  = tmpreal(gid,5)
         cp(k)%ara2  = tmpreal(gid,6)
         cp(k)%ara3  = tmpreal(gid,7)
         cp(k)%ara4  = tmpreal(gid,8)
         cp(k)%arw1  = tmpreal(gid,9)
         cp(k)%arw2  = tmpreal(gid,10)
         cp(k)%arw3  = tmpreal(gid,11)
         cp(k)%arw4  = tmpreal(gid,12)
         
      end do
      
      ! --------------------
      
      if (logit) write (logunit,*) 'Reading topo parameters (bf)'
      
      fname = '/bf.dat'
      
      istat = open_land_param_file(                                                 &
           10, .true., dummy_logical, N_search_dir, fname, top_path, search_dir)
      
      tmptileid = 0
      
      tmpreal   = nodata_generic
      
      do n=1,N_tiles_land_g
         
         read (10,*) tmptileid(n), dummy_int, (tmpreal(n,m), m=1,4)
         
      end do
      
      close (10,status='keep')
      
      if (logit) write (logunit,*) 'done reading'
      if (logit) write (logunit,*)
      
      do k=1,N_tiles_land_f
         
         ! this check works only for "SiB2_V2" version
         gid = tile_coord_f(k)%tile_id
         if (tile_coord_f(k)%tile_id/=tmptileid(gid)) then
            err_msg = 'something wrong with bf parameters'
            call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
         end if
         
         ! ---------
         
         if (cp(k)%gnu/=tmpreal(gid, 1)) then
            err_msg = 'land(): something wrong with gnu'
            call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
         end if
         cp(k)%bf1  = tmpreal(gid, 2)
         cp(k)%bf2  = tmpreal(gid, 3)
         cp(k)%bf3  = tmpreal(gid, 4)
         
      end do
      
      ! --------------------
      
      if (logit) write (logunit,*) 'Reading topo parameters (ts)'
      
      fname = '/ts.dat'
      
      istat = open_land_param_file(                                                 &
           10, .true., dummy_logical, N_search_dir, fname, top_path, search_dir)
      
      tmptileid = 0
      
      tmpreal   = nodata_generic
      
      do n=1,N_tiles_land_g
         
         read (10,*) tmptileid(n), dummy_int, (tmpreal(n,m), m=1,5)
         
      end do
      
      close (10,status='keep')
      
      if (logit) write (logunit,*) 'done reading'
      if (logit) write (logunit,*)
      do k=1,N_tiles_land_f
         
         ! this check works only for "SiB2_V2" version
         
         gid = tile_coord_f(k)%tile_id
         if (tile_coord_f(k)%tile_id/=tmptileid(gid)) then
            err_msg = 'something wrong with ts parameters'
            call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
         end if
         
         ! -------
         
         if (cp(k)%gnu/=tmpreal(gid,1)) then
            err_msg = 'land(): something wrong with gnu'
            call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
         end if
         cp(k)%tsa1  = tmpreal(gid,2)
         cp(k)%tsa2  = tmpreal(gid,3)
         cp(k)%tsb1  = tmpreal(gid,4)
         cp(k)%tsb2  = tmpreal(gid,5)
         
      end do
      
      ! ---------------------------------------------------------------------
      
      if (logit) write (logunit,*) 'computing derived land surface parameters...'
      if (logit) write (logunit,*)
      
      do k=1,N_tiles_land_f
         
         ! Three soil depths for soil moisture model: 
         !
         ! dzsf: surface layer
         ! dzrz: root zone        -> water capacity of the root zone
         ! dzpr: unsaturated zone -> approx depth-to-bedrock
         !
         ! NOTE: Units of dz** are [mm] while excess/deficits from catchment()
         !       are in SI units (ie kg/m^2) or loosely speaking, in mm of water.
         !       In other words, density of water (1000 kg/m^3) is built 
         !       into dz** (reichle, 5 Feb 04).
         
         cp(k)%dzsf = dzsf
         
         cp(k)%dzrz = 1000.
         
         ! changed re-setting of dzrz back to earlier value because
         ! Sarith parameters are in fact consistent that the earlier version
         ! reichle, 12 Sep 2007
         !
         ! cp(k)%dzpr = max(1500., cp(k)%dpth)
         !
         ! previously, root zone depth ranged from .75m to 1m, which
         ! is inconsistent with subroutine catchment(), where root
         ! zone depth is hard-wired to 1m, and with the time scale
         ! parameters, that have been derived for 1m root zone depth
         ! (THE LATTER IS IN FACT *NOT* TRUE - reichle, 12 Sep 2007)
         ! - reichle, 30 May 2003
         
         cp(k)%dzpr = max(1000., cp(k)%dpth)
         
         if (cp(k)%dzrz > 0.75*cp(k)%dzpr)     cp(k)%dzrz = 0.75*cp(k)%dzpr
         
         ! soil storages
         
         cp(k)%vgwmax = cp(k)%poros*cp(k)%dzrz
         
         z_in_m = cp(k)%dzpr/1000.
         
         term1 = -1.+((cp(k)%psis-z_in_m)/cp(k)%psis)**((cp(k)%bee-1.)/cp(k)%bee)
         
         term2 = cp(k)%psis*cp(k)%bee/(cp(k)%bee-1)
         
         cp(k)%cdcr1 = 1000.*cp(k)%poros*(z_in_m-(-term2*term1))
         
         cp(k)%cdcr2 = (1.-cp(k)%wpwet)*cp(k)%poros*cp(k)%dzpr
         
         ! soil depths for ground temperature model
         
         if (N_gt/=6) then
            
            write (tmpstring10,*) N_gt
            
            err_msg = 'using N_gt = ' // trim(tmpstring10) // &
                 'but only 6 layer depths are specified.'
            call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
            
         end if
         
         cp(k)%dzgt(1) =  0.0988
         cp(k)%dzgt(2) =  0.1952
         cp(k)%dzgt(3) =  0.3859
         cp(k)%dzgt(4) =  0.7626
         cp(k)%dzgt(5) =  1.5071
         cp(k)%dzgt(6) = 10.0000
         
      end do
      
    end subroutine read_cat_param
    
    ! **********************************************************************************
  
    subroutine write_cat_param(cat_param, N_land_tiles_f)
      type(cat_param_type), intent(in) :: cat_param(:)
      integer,intent(in) :: N_land_tiles_f
      character(len=512):: fname
      type(date_time_type) :: start_time
      
      integer :: k,n
      
      read(ymdhm(1:4),*) start_time%year  ! 4-digit year
      read(ymdhm(5:6),*) start_time%month ! month in year
      read(ymdhm(7:8),*) start_time%day   ! day in month
      read(ymdhm(9:10),*) start_time%hour  ! hour of day
      read(ymdhm(11:12),*) start_time%min  
      start_time%sec = 0
      start_time%pentad  = -9999        ! pentad of year
      start_time%dofyr   = -9999   
      
      fname = get_io_filename(trim(out_path), trim(exp_id),'ldas_catparam', date_time=start_time, &
           dir_name='rc_out', file_ext='.bin')
      
      open(10, file=trim(fname), form='unformatted', status='unknown', action='write')
      
      print*, 'Writing catparam file : ' // trim(fname)
      
      write (10) (cat_param(n)%dpth,       n=1,N_land_tiles_f)
      
      write (10) (cat_param(n)%dzsf,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%dzrz,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%dzpr,       n=1,N_land_tiles_f)
      
      do k=1,N_gt
         write (10) (cat_param(n)%dzgt(k), n=1,N_land_tiles_f)
      end do
      
      write (10) (cat_param(n)%poros,      n=1,N_land_tiles_f)
      write (10) (cat_param(n)%cond,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%psis,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%bee,        n=1,N_land_tiles_f)
      
      write (10) (cat_param(n)%wpwet,      n=1,N_land_tiles_f)
      
      write (10) (cat_param(n)%gnu,        n=1,N_land_tiles_f)
      
      write (10) (cat_param(n)%vgwmax,     n=1,N_land_tiles_f)
      
      write (10) (real(cat_param(n)%vegcls),     n=1,N_land_tiles_f)
      write (10) (real(cat_param(n)%soilcls30),  n=1,N_land_tiles_f)
      write (10) (real(cat_param(n)%soilcls100), n=1,N_land_tiles_f)
      
      write (10) (cat_param(n)%bf1,        n=1,N_land_tiles_f)
      write (10) (cat_param(n)%bf2,        n=1,N_land_tiles_f)
      write (10) (cat_param(n)%bf3,        n=1,N_land_tiles_f)
      write (10) (cat_param(n)%cdcr1,      n=1,N_land_tiles_f)
      write (10) (cat_param(n)%cdcr2,      n=1,N_land_tiles_f)
      write (10) (cat_param(n)%ars1,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%ars2,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%ars3,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%ara1,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%ara2,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%ara3,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%ara4,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%arw1,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%arw2,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%arw3,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%arw4,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%tsa1,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%tsa2,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%tsb1,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%tsb2,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%atau,       n=1,N_land_tiles_f)
      write (10) (cat_param(n)%btau,       n=1,N_land_tiles_f)
      
      write (10) (cat_param(n)%gravel30,   n=1,N_land_tiles_f)
      write (10) (cat_param(n)%orgC30  ,   n=1,N_land_tiles_f)
      write (10) (cat_param(n)%orgC    ,   n=1,N_land_tiles_f)
      write (10) (cat_param(n)%sand30  ,   n=1,N_land_tiles_f)
      write (10) (cat_param(n)%clay30  ,   n=1,N_land_tiles_f)
      write (10) (cat_param(n)%sand    ,   n=1,N_land_tiles_f)
      write (10) (cat_param(n)%clay    ,   n=1,N_land_tiles_f)
      write (10) (cat_param(n)%wpwet30 ,   n=1,N_land_tiles_f)
      write (10) (cat_param(n)%poros30 ,   n=1,N_land_tiles_f)
      
      write (10) (cat_param(n)%veghght ,   n=1,N_land_tiles_f)
      
      close (10,status='keep')
      
    end subroutine write_cat_param
    
  end subroutine create_mapping
  
  ! ********************************************************************
  
  subroutine read_mapping( mapping_file, N_types,  tile_types,  N_tiles_r, N_tiles_f, f2r, r2g)
    
    character(*),                                 intent(in)  :: mapping_file
    integer,                                      intent(out) :: N_types
    integer, dimension(:), allocatable, optional, intent(out) :: tile_types
    integer, dimension(:), allocatable, optional, intent(out) :: N_tiles_r
    integer, dimension(:), allocatable, optional, intent(out) :: N_tiles_f
    integer, dimension(:), allocatable, optional, intent(out) :: f2r
    integer, dimension(:), allocatable, optional, intent(out) :: r2g

    ! ------------------------------
    
    logical :: file_exist
    integer, dimension(:), allocatable :: N_tiles_r_tmp, N_tiles_f_tmp
 
    inquire(file=mapping_file,exist=file_exist)
    if(file_exist) then
       open(40,file= mapping_file,form='formatted',action='read',status='old')
       read(40,*)N_types
       allocate(N_tiles_r_tmp(N_types))
       allocate(N_tiles_f_tmp(N_types))

       if (present(tile_types)) then
          allocate(tile_types(N_types))
          read(40,*) tile_types
       else
          read(40,*) ! read off tile_types
       endif

       read(40,*) N_tiles_r_tmp
       read(40,*) N_tiles_f_tmp

       if (present(f2r)) then
          allocate(f2r(sum(N_tiles_f_tmp)))
          read(40,*) f2r
       else
          read(40,*)         ! skip over f2r
       endif
       if (present(r2g)) then
          allocate(r2g(sum(N_tiles_r_tmp)))
          read(40,*) r2g
       else
          read(40,*)         ! skip over r2g
       endif
       
       if (present(N_tiles_r)) N_tiles_r = N_tiles_r_tmp
       if (present(N_tiles_f)) N_tiles_f = N_tiles_f_tmp

       close(40)
    else
       print*, "ERROR, mapping file does not exist: ", trim(mapping_file)
    endif
    
  end subroutine read_mapping
  
  ! ********************************************************************
  
  subroutine createZoominTilefile( mapping_file, orig_tile, new_tile)
    
    character(*), intent(in) :: mapping_file
    character(*), intent(in) :: orig_tile
    character(*), intent(in) :: new_tile

    ! ---------------------------------------
    
    character(len=256) :: line
    
    logical :: file_exist, isNC4
    
    integer, dimension(:),allocatable :: f2g, f2r,r2g, tile_types, N_tiles_r, N_tiles_f

    integer :: n,stat, ty, N_types, nx, ny, file_type, status, N_PfafCat

    integer :: n_tiles, N_grids, g_id, f_id
    integer :: IM(2), JM(2)
    integer, allocatable :: iTable(:,:)
    real(KIND=REAL64), allocatable :: rTable(:,:)
    character(len=128) :: Gnames(2)
    character(len=4) :: typ_str, typ_str_exclude
    character(len=*), parameter :: Iam = 'createZoominTilefile'
    
    inquire(file=trim(orig_tile),exist=file_exist)
    if( .not. file_exist) stop ("original tile file does not exist")
    
    ! Set default Zoom in tile file name
    call read_mapping( mapping_file, N_types, tile_types=tile_types, N_tiles_r=N_tiles_r, N_tiles_f=N_tiles_f, f2r=f2r, r2g=r2g)
    if( all(N_tiles_r == N_tiles_f)) then
       print*, "Domain is the same, no need to create tile file..."
       return
    endif

    g_id  = 1
    f_id  = 1 
    f2g = r2g(f2r)

    call MAPL_NCIOGetFileType(orig_tile, file_type, rc=status)
    isNC4   = (file_type == MAPL_FILETYPE_NC4)

    if (isNC4) then

      call MAPL_ReadTilingNC4(orig_tile, GridName=GNames, im=im, jm=jm, nx=nx, ny=ny, n_grids = n_grids, n_tiles=n_tiles, &
                               iTable=iTable, rTable=rTable, N_PfafCat=N_PfafCat, rc=status)
      do n = 1, n_tiles
        if (any(tile_types == iTable(n,0))) then
           if (f_id > size(f2g)) then
              ! all in-domain tiles found; exclude any remaining tiles of selected types
              iTable(n,0) = iTable(n,0) + ExcludeFromDomain
           else if (f2g(f_id) /= n) then
              iTable(n,0) = iTable(n,0) + ExcludeFromDomain
           else
              f_id = f_id + 1
           endif
        endif
      enddo

      call MAPL_WriteTilingNc4(new_tile, gNames(1:n_grids), im(1:n_grids), jm(1:N_grids), &
                               nx, ny, iTable, rTable, N_PfafCat=N_PfafCat, rc=status)

    else
       open(40,file=trim(orig_tile),action="read")
       open(50,file=trim(new_tile),action="write")
       
       ! copy the header back into the output tile file
       ! (also corrects bug in EASE *.til files that have "n_grids=1" in line 2 but
       !  still contain three additional lines for second grid definition)
       do n=1,5
          read(40,'(A)') line
          if(n==1) then
             read(line,*) n_tiles
          endif
          if(n==2) then
             read(line,*) n_grids
          endif
          write(50,'(A)') trim(line)
       enddo
       if (n_grids==2) then
          do n=1,3
             read(40,'(A)') line
             write(50,'(A)') trim(line)
          enddo
       endif
       
       do while(.true.)
          ! read one line of *.til file
          read(40,'(A)',IOSTAT=stat) line
          if(IS_IOSTAT_END(stat)) exit
          ! extract first "integer" in "line" and put into "ty"
          read(line,*) ty
          
          if( any( tile_types == ty)) then
             ! here g_id is (consecutive) id of the global *land* tiles
             if (f2g(f_id) /= g_id) then
                ! if tile is not in Zoom in domain, replace ty  in "line" with 1000+ty"
                write(typ_str, '(I0)') ty
                typ_str = adjustr(typ_str)
                n=index(line, typ_str)
                write(typ_str_exclude, '(I0)') ty + ExcludeFromDomain
                line(n:n+3) = typ_str_exclude
             else
                f_id = f_id + 1
                if (f_id > size(f2g)) f_id = 1 ! just set a number to prevent over flow, it would never come back here 
             endif
          endif
          ! write "line" into the output tile file
          write(50,'(A)') trim(line)
          g_id = g_id+1
       enddo
       close(40)
       close(50)
     endif 
  end subroutine createZoominTilefile
  
  ! ********************************************************************
  
  subroutine createZoominBC(mapping_file, orig_BC, new_BC)
    
    character(*),intent(in) :: mapping_file
    character(*),intent(in) :: orig_BC
    character(*),intent(in) :: new_BC

    ! -------------------------------------------
    
    real,dimension(14) :: tmprealvec14
    real,allocatable ::   tmpvec(:)  
    integer :: istat, N_tiles_land_r, N_tiles_land_f, N_types
    integer,dimension(:),allocatable :: f2r_land, f2r, r2g, tile_types, N_tiles_r, N_tiles_f

    call read_mapping( mapping_file, N_types, tile_types=tile_types, N_tiles_r=N_tiles_r, N_tiles_f=N_tiles_f, f2r=f2r, r2g=r2g)
    if (tile_types(1) /= MAPL_LAND)   return
    if (N_tiles_r(1) == N_tiles_f(1) ) return
    N_tiles_land_f =  N_tiles_f(1)   
    N_tiles_land_r =  N_tiles_r(1)
    f2r_land = f2r(1:N_tiles_land_f)
    
    allocate(tmpvec(N_tiles_land_r))
    open(10,file=trim(orig_BC),form='unformatted',action='read',status='old',iostat=istat)
    open(20,file=trim(new_BC),form='unformatted',action='write')
    
    do while(.true.)
       read(10,iostat=istat) tmprealvec14
       if(IS_IOSTAT_END(istat)) exit
       read(10) tmpvec
       write(20) tmprealvec14
       write(20) tmpvec(f2r_land)
    enddo
    close(10)
    close(20)
    deallocate(tmpvec)
  end subroutine createZoominBC

  ! ***************************************
  
  subroutine createZoominRestart(mapping_file, orig_rst, new_rst, tile_type)
    
    character(*), intent(in) :: mapping_file
    character(*), intent(in) :: orig_rst
    character(*), intent(in) :: new_rst
    integer,      intent(in) :: tile_type

    ! -------------------------------------------
    
    integer :: istat, file_type, rc,i, j, ndims
    real,allocatable :: tmp1(:)
    type(Netcdf4_FileFormatter) :: InFmt,OutFmt
    type(FileMetadata)        :: OutCfg
    type(FileMetadata)        :: InCfg
    integer                   :: dim1,dim2
    type(StringVariableMap), pointer :: variables
    type(Variable), pointer :: var
    type(StringVariableMapIterator) :: var_iter
    type(StringVector), pointer :: var_dimensions
    character(len=:), pointer :: vname,dname
    integer ::n, N_r, N_f, N_types, r_starts, f_starts
    integer,dimension(:),allocatable :: f2r, r2g, f2r_, tile_types, N_tiles_r, N_tiles_f
    logical :: isNC4  
 
    call read_mapping( mapping_file, N_types, tile_types=tile_types, N_tiles_r=N_tiles_r, N_tiles_f=N_tiles_f, f2r=f2r, r2g=r2g)

    do n = 1, N_types
      if (tile_types(n) == tile_type) then
        N_f =  N_tiles_f(n)
        N_r =  N_tiles_r(n)
        exit
      endif
    enddo

    if (N_r == N_f) return

    r_starts = sum(N_tiles_r(1:n-1))
    f_starts = sum(N_tiles_f(1:n-1))

    f2r_ = f2r( f_starts+1: f_starts+N_f)
    f2r_ = f2r_ - r_starts

    allocate(tmp1(N_r))
    
    ! check file type
    
    call MAPL_NCIOGetFileType(orig_rst, file_type,rc=rc)
    isNC4   = (file_type == MAPL_FILETYPE_NC4)
 
    if ( .not. isNC4 ) then
       print*, "Do not support binary restart"
    else
       
       ! file_type = 0 : nc4 output file will also be nc4
       
       call InFmt%open(trim(orig_rst), pFIO_READ,rc=rc)
       InCfg  = InFmt%read(rc=rc)
       OutCfg = InCfg
       
       call OutCfg%modify_dimension('tile', size(f2r_), rc=rc)
       
       call OutFmt%create(trim(new_rst),rc=rc)
       call OutFmt%write(OutCfg,rc=rc)
       
       variables => InCfg%get_variables()
       var_iter = variables%begin()
       do while (var_iter /= variables%end())
          
          vname => var_iter%key()
          var => var_iter%value()
          var_dimensions => var%get_dimensions()
          
          ndims = var_dimensions%size()
          
          if (trim(vname) =='time') then
             call var_iter%next()
             cycle
          endif
          
          if (ndims == 1) then
             call MAPL_VarRead (InFmt,vname,tmp1)
             call MAPL_VarWrite(OutFmt,vname,tmp1(f2r_))
          else if (ndims == 2) then
             
             dname => var%get_ith_dimension(2)
             dim1=InCfg%get_dimension(dname)
             do j=1,dim1
                call MAPL_VarRead ( InFmt,vname,tmp1 ,offset1=j)
                call MAPL_VarWrite(OutFmt,vname,tmp1(f2r_),offset1=j)
             enddo
             
          else if (ndims == 3) then
             
             dname => var%get_ith_dimension(2)
             dim1=InCfg%get_dimension(dname)
             dname => var%get_ith_dimension(3)
             dim2=InCfg%get_dimension(dname)
             do i=1,dim2
                do j=1,dim1
                   call MAPL_VarRead ( InFmt,vname,tmp1 ,offset1=j,offset2=i)
                   call MAPL_VarWrite(OutFmt,vname,tmp1(f2r_) ,offset1=j,offset2=i)
                enddo
             enddo
             
          end if
          call var_iter%next()
       enddo
       call inFmt%close(rc=rc)
       call OutFmt%close(rc=rc)
    end if ! file type nc4
    print*, "done create Zoom in restart of type", tile_type
  end subroutine createZoominRestart
 
  ! ********************************************************************
  
  subroutine createZoominVegRestart( mapping_file, orig_veg, new_veg)
    
    character(*), intent(in) :: mapping_file
    character(*), intent(in) :: orig_veg
    character(*), intent(in) :: new_veg

    ! ------------------------------------------
    
    integer :: istat
    real,allocatable :: rity(:)
    real,allocatable :: z2(:)
    real,allocatable :: ascatz0(:)
    real,allocatable :: tmp(:)
    
    integer :: N_tiles_land_r, N_tiles_land_f, N_types
    integer,dimension(:),allocatable :: f2r, r2g, f2r_land, tile_types, N_tiles_r, N_tiles_f

    integer :: file_type
    type(Netcdf4_FileFormatter) :: InFmt,OutFmt
    type(FileMetadata)        :: OutCfg
    type(FileMetadata)        :: InCfg
    
    type(StringVariableMap), pointer :: variables
    type(StringVariableMapIterator) :: var_iter
    character(len=:), pointer :: vname
    integer :: rc
    logical :: isNC4
 
    call read_mapping( mapping_file, N_types, tile_types=tile_types, N_tiles_r=N_tiles_r, N_tiles_f=N_tiles_f, f2r=f2r, r2g=r2g)

    if (tile_types(1) /= MAPL_LAND)   return
    if (N_tiles_r(1) == N_tiles_f(1) ) return
    N_tiles_land_f =  N_tiles_f(1)
    N_tiles_land_r =  N_tiles_r(1)

    allocate(rity(N_tiles_land_r))
    allocate(z2(N_tiles_land_r))
    allocate(ascatz0(N_tiles_land_r))
    
    f2r_land = f2r(1:N_tiles_land_f)

    call MAPL_NCIOGetFileType(orig_veg, file_type,rc=rc)
    isNC4   = (file_type == MAPL_FILETYPE_NC4)
 
    if ( .not. isNC4 ) then
       open(10,file=trim(orig_veg),form='unformatted',action='read',status='old',iostat=istat)
       open(20,file=trim(new_veg),form='unformatted',action='write')
       read(10) rity 
       read(10) z2 
       read(10) ascatz0 
       write(20) rity(f2r_land)
       write(20) z2(f2r_land) 
       write(20) ascatz0(f2r_land) 
       
       close(10)
       close(20)
    else
       ! nc4 in and out file will also be nc4
       call InFmt%open(trim(orig_veg), pFIO_READ,rc=rc)
       InCfg = InFmt%read(rc=rc)
       OutCfg = InCfg
       
       call OutCfg%modify_dimension('tile', N_tiles_land_f, rc=rc)
       
       call OutFmt%create(trim(new_veg),rc=rc)
       call OutFmt%write(OutCfg,rc=rc)
       
       variables => InCfg%get_variables()
       var_iter = variables%begin()
       allocate(tmp(N_tiles_land_r))
       do while (var_iter /= variables%end())
          vname => var_iter%key()
          call MAPL_VarRead (InFmt,vname,tmp)
          call MAPL_VarWrite(OutFmt,vname,tmp(f2r_land))
          call var_iter%next()
       enddo
       
       call inFmt%close(rc=rc)
       call OutFmt%close(rc=rc)
       deallocate(tmp)
    endif
    
  end subroutine createZoominVegRestart
  
  ! ********************************************************************
  
  subroutine correctEase(orig_ease,new_ease)
    
    ! This subroutine corrects for a bug that is present in some EASE *.til files
    ! through at least Icarus-NLv4.
    ! Affected files state "n_grids=1" in line 2 of the header, but the header still includes
    ! three additional lines for a second grid, which throws off the canonical *.til reader
    ! (subroutine LDAS_read_til_file()).
    !
    ! This subroutine creates a second, corrected version of the *.til file that can be
    ! read with the canonical reader during ldas_setup.
    !
    ! - reichle,  2 Aug 2020
    
    character(*),intent(in) :: orig_ease
    character(*),intent(in) :: new_ease

    ! -------------------------------------
    
    logical :: file_exist,is_oldEASE, isNC4
    integer :: i, n_tiles, n_grids, file_type, status
    character(len=256) :: tmpline
    
    inquire(file=trim(orig_ease),exist=file_exist)
    if( .not. file_exist) stop (" no ease_tile_file")
    call MAPL_NCIOGetFileType(orig_ease, file_type, rc=status)
    isNC4   = (file_type == MAPL_FILETYPE_NC4)

    if (isNC4) then
       print*, "isNC4 tile file, no need to be corrected"
       return
    endif 
    open(55,file=trim(orig_ease),action='read')
    read(55,*) n_tiles
    read(55,*) n_grids
    read(55,*)
    read(55,*)
    read(55,*)
    read(55,'(A)') tmpline
    close(55)
    
    is_oldEASE= .false.
    if(n_grids==1 .and. index(tmpline,'OCEAN')/=0) is_oldEASE=.true.
    
    if( is_oldEASE) then
       open(55,file=trim(orig_ease),action='read')
       open(56,file=trim(new_ease),action='write')
       do i =1,5
          read(55,'(A)')tmpline
          write(56,'(A)')trim(tmpline)
       enddo
       read(55,*)
       read(55,*)
       read(55,*)
       do i=1,n_tiles
          read(55,'(A)')tmpline
          write(56,'(A)')trim(tmpline)
       enddo
       close(56)
       close(55)
    end if
    
  end subroutine correctEase
  
  ! ********************************************************************
  !
  ! subroutine to optimize the domain setup (domain decomposition and processor layout)
  !
  ! The domain is cut into N_proc stripes, where
  !   - N_proc is the number of processors used for the model simulation (i.e., excl. OSERVER tasks)
  !   - a stripe cuts across the entire north-south extent of the domain (lat-lon, EASE) or
  !      across an entire face (cube-sphere) -- see below
  !   - each stripe must be at least two grid cells thick
  !   - each stripe should contain roughly the same number of land *tiles*
  !
  ! For lat-lon and EASE grid tile spaces:
  !   - cut into N_proc stripes of size N_lat-by-IMS(k),  k=1:N_proc, IMS(k)>=2,
  !     where IMS(k)=no. of grid cells in longitude direction ("thickness" of stripe k) is
  !     written into file IMS.rc
  ! For cube-sphere grid tile spaces:
  !   - cut into N_proc stripes of size N_face-by-JMS(k), k=1:N_proc, JMS(k)>=2,
  !     where JMS(k)=no. of grid cells ("thickness" of stripe k) is written
  !     into file JMS.rc
  !
  !         cube-sphere           lat-lon/EASE
  ! ---------------------------------------------------
  ! NX:     1                     N_proc
  ! NY:     N_proc                1
  !         JMS.rc                IMS.rc
  
  subroutine optimize_latlon(fname_tilefile, N_proc_string, optimized_file, run_dir, types)
    
    character(*),           intent(in) :: fname_tilefile  ! file name (with path) of tile file (*.til)
    character(*),           intent(in) :: N_proc_string   ! *string* w/ no. of processors (or tasks), excl. OSERVER tasks
    character(*),           intent(in) :: optimized_file  
    character(*),           intent(in) :: run_dir  
    integer,      optional, intent(in) :: types(:)

    ! local variables
    integer :: N_proc
    integer :: n_tiles,N_lon,N_lat,n_grids
    integer,allocatable :: tilePosition(:)
    integer,allocatable :: IMS(:),JMS(:), typs(:), II(:), JJ(:)
    integer,allocatable :: local_tile(:)
    integer :: total_tile
    integer :: n,typ,tmpint
    real ::  tmpreal
    integer :: avg_tile,n0,local
    integer :: i,s,e,j,k,n1,n2, s1, s2, IM(2), JM(2)
    logical :: file_exist
    character(len=256):: tmpLine
    character(len=128):: gridname, gNames(2)
    real :: rate,rates(60),maxf(60)
    integer :: IMGLOB, JMGLOB, file_type, status
    integer :: face(6),face_land(6)
    logical :: forward, isNC4
    character(len=:), allocatable :: IMS_file, JMS_File
    integer, allocatable :: tile_types(:), iTable(:,:)   
    character(len=*), parameter :: Iam = 'optimize_latlon'
    character(len=400)          :: err_msg

    ! -----------------------------
    
    read (N_proc_string,*) N_proc   ! input is string for historical reasons...
    
    ! get tile info
    if (present(types)) then
       tile_types = types
    else
       tile_types = [MAPL_LAND]
    endif

    inquire(file=trim(fname_tilefile),exist=file_exist)
    if( .not. file_exist) then
       err_msg = 'tile file does not exist: ' //trim(fname_tilefile)
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)       
    end if

    call MAPL_NCIOGetFileType(trim(fname_tilefile), file_type, rc=status)
    isNC4   = (file_type == MAPL_FILETYPE_NC4)
    
    if (isNC4) then
       call MAPL_ReadTilingNC4(trim(fname_tilefile), GridName=GNames, im=im, jm=jm, n_Grids=n_grids, n_tiles=n_tiles, &
                               iTable=iTable, rc=status)
       gridname = GNames(1)
       n_lon    = IM(1)
       n_lat    = JM(1)
 
    else    
       open (10, file=trim(fname_tilefile), form='formatted', action='read')
       read (10,*) n_tiles
       read (10,*) n_grids         ! some number (?)
       read (10,*) gridname       ! some string describing tile definition grid (?)
       read (10,*) N_lon
       read (10,*) n_lat
    endif

    allocate(typs(n_tiles), II(n_tiles), JJ(n_tiles))

    if (index(gridname,"CF") /=0) then    ! cube-sphere tile space
       
       IMGLOB = N_lon                     ! e.g.,  180 for c180
       JMGLOB = N_lat                     ! e.g., 1080 for c180  (6*180=1080)
       if(JMGLOB/6 /= IMGLOB) then
          err_msg = 'wrong im, jm'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       end if
       
       allocate(tilePosition(JMGLOB))
       tilePosition = 0
       total_tile   = 0


       if (.not. isNC4) then
          if(n_grids==2) then
             read (10,*)          ! some string describing ocean grid                   (?)
             read (10,*)          ! # ocean grid cells in longitude direction (N_i_ocn) (?)
             read (10,*)
          endif
          do n = 1, n_tiles
            read (10,*)  &
               typs(n),           &   !  1
               tmpreal,       &   !  2  *
               tmpreal,       &   !  3
               tmpreal,       &   !  4
               ii(n) ,        &   !  5
               jj(n)            !  5
          enddo
          close(10)
       else
          typs  = iTable(:,0)
          II    = iTable(:,2) 
          JJ    = iTable(:,3) 
       endif

       do n = 1,n_tiles
          typ = typs(n)
          i   = II(n)
          j   = jj(n)

          if(any (tile_types == typ)) then
             total_tile=total_tile+1
             tilePosition(j) = tilePosition(j)+1
          endif
          
       enddo
       
       if(mod(N_proc,6) /=0) then
          print*,"WARNING: ntasks should be adjusted to multiple of 6 for cubed-sphere grid :",N_proc
          N_proc = N_proc-mod(N_proc,6)
       endif
       
       print*, "total tiles: ", total_tile
       
       if(sum(tilePosition) /= total_tile) print*, "wrong counting of land"
       
       do k=1,6
          n1 = (k-1)*IMGLOB+1
          n2 = k*IMGLOB
          face_land(k) = sum(tilePosition(n1:n2)) 
          face(k) = nint(1.0*face_land(k)/total_tile * N_proc)
          ! ensure each face has at least 1 process
          if ( face(k) == 0)       face(k) = 1
          ! ensure that the stripe for each process can be at least 2 cells wide
          if ( face(k) > IMGLOB/2) face(k) = IMGLOB/2  
       enddo
       
       ! now make sure sum(face) == N_proc
       k=sum(face)-N_proc
       
       if (k < 0) then
          do i=1, -k
             n=minloc(face,DIM=1)
             face(n) = face(n)+1
          enddo
       else
          do i = 1,k
             n=maxloc(face,DIM=1)
             face(n) = face(n)-1
          enddo
       endif
       
       if (sum(face) /= N_proc) then
          err_msg = 'wrong proc face'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)       
       end if
          

       ! 2) each process should have average land tiles

       ALLOCATE(JMS(N_proc))
       do k = 1, 6
          n1 = (k-1)*IMGLOB+1
          n2 = k*IMGLOB
          s1 = sum(face(1:k-1)) + 1
          s2 = sum(face(1:k))
          call equal_partition(tilePosition(n1:n2), JMS(s1:s2))
       enddo

       if( sum(JMS) /= JMGLOB) then
          print*, sum(JMS), JMGLOB
          err_msg = 'wrong cs-domain distribution in the first place'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       endif 
       ! adjust JMS.rc to make sure each processor has at least 2 grid cells in j dimension 
       ! (i.e., each proc's subdomain must include at least 2 latitude stripes;
       !  stripes of grid cells may or may not contain land tiles)
       j = 1
       do k = 1,6
          n1 = j
          n2 = j+face(k)-1
          do i = n1,n2
             if(JMS(i) == 0) then
                n = maxloc(JMS(n1:n2),DIM=1)
                JMS(i) = 1
                JMS(n+n1-1) = JMS(n+n1-1)-1
             endif
             if(JMS(i) == 1) then
                n = maxloc(JMS(n1:n2),DIM=1)
                JMS(i) = 2
                JMS(n+n1-1) = JMS(n+n1-1)-1
             endif
          enddo
          j=j+face(k)
       enddo

       if (any(JMS <=1)) then
          err_msg = 'too many processors for this resolution'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       endif

       allocate(local_tile(N_Proc), source = 0)
       s1 = 1
       do n = 1, N_proc
          s2 = s1+JMS(n) - 1
          local_tile(n) = sum(tilePosition(s1:s2))
          s1 = s2 + 1
       enddo
 
       print*,"tile_distribute: ",local_tile
       print*, "JMS.rc", JMS
       if( sum(JMS) /= JMGLOB) then
          print*, sum(JMS), JMGLOB
          err_msg = 'wrong cs-domain distribution'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       endif
       tmpint = 0
       k = 0
       do n = 1, N_proc
          tmpint= tmpint+JMS(n)
          if( tmpint == IMGLOB) then
             k=k+1
             tmpint = 0
          endif
       enddo
       
       if( k /=6 ) then
          err_msg = 'one or more processes may have tiles from two or more faces'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)      
       end if

       open(10,file=optimized_file,action='write')
       write(10,'(A)')    "GEOSldas.GRIDNAME:  " // trim(gridname)
       write(10,'(A)')    "GEOSldas.GRID_TYPE:  Cubed-Sphere"
       write(10,'(A)')    "GEOSldas.NF:  6"
       write(10,'(A,I6)') "GEOSldas.IM_WORLD: ", IMGLOB
       write(10,'(A)')    "GEOSldas.LM:   1"
       write(10,'(A,I5)') "NY: ",N_proc
       write(10,'(A)')    "NX:   1"
       write(10,'(A)')    "GEOSldas.JMS_FILE:    JMS.rc"
       close(10)
       
       JMS_file = trim(run_dir)//"/JMS.rc"
       open(10,file=JMS_file ,action='write')
       write(10,'(I5,I5)') N_proc, maxval(face)
       do n=1,N_proc
          write(10,'(I8)') JMS(n)
       enddo
       close(10)
       
    else    
       
       ! *not* cube-sphere tile space
       
       allocate(IMS(N_Proc))
       allocate(local_tile(N_Proc))
       IMS=0
       local_tile = 0
       
       ! NOTE:
       !  There is a bug in at least some EASE *.til files through at least Icarus-NLv4.
       !  Affected files state "n_grids=1" in line 2 of the header, but the header still includes
       !  three additional lines for a second grid.
       !
       !  The "else" block below corrects for this bug.
       !
       !  Elsewhere, LDAS pre-processing corrects for this bug through subroutine correctEase() in
       !  preprocess_LDAS.F90, which creates a second, corrected version of the *.til file during
       !  ldas_setup.
       !
       ! -reichle, 2 Aug 2020
      
       if (isNC4) then 

          typs  = iTable(:,0)
          II    = iTable(:,2) 
          JJ    = iTable(:,3) 
       else
          if(n_grids==2) then
             read (10,*)          ! some string describing ocean grid                   (?)
             read (10,*)          ! # ocean grid cells in longitude direction (N_i_ocn) (?)
             read (10,*)   
             read(10,'(A)') tmpLine
          else
             read(10,'(A)') tmpLine
             if (index(tmpLine,"OCEAN") /=0) then
                read (10,*)          ! some string describing ocean grid                   (?)
                read (10,*)          ! # ocean grid cells in longitude direction (N_i_ocn) (?)
                read (10,*)   
                read(10,'(A)') tmpLine
             endif
          endif
          read (tmpLine,*)    &
            typs(1),          &   !  1
            tmpreal,       &   !  2  *
            tmpreal,       &   !  3
            tmpreal,       &   !  4
            ii(1)
          do n=2, n_tiles
            read (10,*)       &
               typs(n),       &   !  1
               tmpreal,       &   !  2  *
               tmpreal,       &   !  3
               tmpreal,       &   !  4
               ii(n)              !  5
           enddo
           close(10)
       endif
       
       if (index(gridname,'EASE') /=0) then
          s=0
          e=N_lon-1
       else
          s=1
          e=N_lon
       endif
       allocate(tilePosition(s:e))
       
       tilePosition=0
       total_tile= 0
       
       ! 1) read through tile file, put the land tile into the N_lon of bucket
       
       do n = 1,n_tiles
          typ = typs(n)
          i   = II(n)

          if (any(tile_types == typ)) then
             total_tile=total_tile+1
             tilePosition(i) = tilePosition(i)+1
          endif
          
       enddo
       
       
       if(sum(tilePosition) /= total_tile) print*, "wrong counting of land"
       
       do n=1,60
          rates(n) = -0.3 + (n-1)*0.01
       enddo
       
       maxf=rms(rates)
       n=minloc(maxf,DIM=1)
       rate = rates(n)
       
       ! 2) each process should have average land tiles
       
       avg_tile = ceiling(1.0*total_tile/N_proc)
       print*,"avg_tile",avg_tile
       
       ! rate is used to readjust the avg_tile
       ! in case that the last processors don't have any land tiles,
       ! we can increase ther rates
       
       avg_tile = avg_tile - nint(rate*avg_tile)
       print*,"re adjust the avg_tile",avg_tile
       tmpint = 0
       local = 1
       n0 = s-1
       forward = .true.
       do n=s,e
          tmpint=tmpint+tilePosition(n)
          if(local == N_proc .and. n < e) cycle ! all lefteover goes to the last process
          if( n==e ) then
             local_tile(local)=tmpint
             IMS(local)=n-n0
             exit
          endif

          if( tmpint .ge. avg_tile ) then
             if (forward .or. n-n0 == 1 ) then
                local_tile(local)=tmpint
                IMS(local)=n-n0
                tmpint=0
                n0=n
                forward = .false.
             else
                local_tile(local) = tmpint - tilePosition(n)
                IMS(local)=(n-1)-n0
                tmpint= tilePosition(n)
                n0 = n-1
                forward = .true.
             endif
             local = local + 1
          endif
       enddo
       print*,"rms rate: ", rms(rate)
       
       print*,"tile_distribute: ",local_tile
       
       if( sum(local_tile) /= total_tile) then
          err_msg = 'wrong distribution'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       end if
       if( sum(IMS) /= N_lon) then          
          err_msg = 'wrong domain distribution'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)          
       end if

       ! redistribute IMS and try to make it >=2 (may be impossible for large N_Proc)
       do i = 1, N_proc
          if(IMS(i) == 0) then
             n = maxloc(IMS,DIM=1)
             IMS(i) = 1
             IMS(n) = IMS(n)-1
          endif
          if(IMS(i) == 1) then
             n = maxloc(IMS,DIM=1)
             IMS(i) = 2
             IMS(n) = IMS(n)-1
          endif
       enddo
       if( any(IMS <=1) ) then
          err_msg = 'Each processor must have at least 2 cells in its longitude stripe. Request fewer processors.'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)          
       end if

       if (index(gridname, 'SMAP') /=0 ) then
          gridname = trim(adjustl(gridname))
          gridname = gridname(6:)
          gridname(7:7) = '_' ! replace '-' with '_'
       endif

       open(10,file=optimized_file, action='write')
       write(10,'(A)')    "GEOSldas.GRID_TYPE:  EASE"
       write(10,'(A)')    "GEOSldas.GRIDNAME:   "//trim(gridname)
       write(10,'(A)')    "GEOSldas.LM:         1"
       write(10,'(A)')    "GEOSldas.POLE:       XY"
       write(10,'(A)')    "GEOSldas.DATELINE:   DE"
       write(10,'(A,I6)') "GEOSldas.IM_WORLD:   ", N_lon
       write(10,'(A,I6)') "GEOSldas.JM_WORLD:   ", N_lat
       
       write(10,'(A,I5)') "NX:                  ",N_proc
       write(10,'(A)')    "NY:                  1"
       
       write(10,'(A)')    "GEOSldas.IMS_FILE:   IMS.rc"
       close(10)
       
       IMS_file = trim(run_dir)//"/IMS.rc"
       open(10,file=IMS_file,action='write')
       write(10,'(I5)') N_proc
       do n=1,N_proc
          write(10,'(I8)') IMS(n)
       enddo
       close(10)
       
    endif
    
  contains 
    
    ! ---------------------------------------------------
    
    elemental function rms(rates) result (f)
      
      real             :: f
      real, intent(in) :: rates
      
      integer :: tmpint,local
      integer :: n0,proc,n
      integer :: avg_tile
      integer,allocatable :: local_tile(:)
      logical :: forward
 
      allocate (local_tile(N_proc))
      local_tile = 0
      avg_tile = ceiling(1.0*total_tile/N_proc)
      avg_tile = avg_tile -nint(rates*avg_tile)

      forward = .true.      
      tmpint = 0
      local = 1
      n0 = s-1
      do n=s,e
         tmpint=tmpint+tilePosition(n)
         if(local == N_proc .and. n < e) cycle ! all lefteover goes to the last process
         if( n==e ) then
            local_tile(local)=tmpint
            exit
         endif
         
         if( tmpint .ge. avg_tile ) then
            if (forward .or. n-n0 == 1 ) then
               local_tile(local)=tmpint
               tmpint=0
               n0=n
               forward = .false.
            else
               local_tile(local) = tmpint - tilePosition(n)
               tmpint= tilePosition(n)
               n0 = n-1
               forward = .true.
            endif
            local = local + 1
         endif
      enddo
      f = 0.0
      do proc = 1, N_proc
         f =max(f,1.0*abs(local_tile(proc)-avg_tile))
      enddo
      deallocate(local_tile)
    end function rms
    
    ! ---------------------------------------------------
    
    subroutine equal_partition(array, distribute)
      
      integer, intent(in)    :: array(:)
      integer, intent(inout) :: distribute(:)

      integer, allocatable   :: ArraySum(:)
      integer, allocatable   :: table(:,:), partition(:,:)
      integer                :: n, k, tmp_max
      integer                :: i, j, p, best, pos

      n = size(array)
      k = size(distribute)
      allocate(arraySum(n))
      allocate(table(k,n), partition(k,n))
      arraySum(1) = array(1)
      do j = 2, n
         arraySum(j) = arraySum(j-1) + array(j)
      enddo

      table = 0
      partition = 0
      do j = 1, n
         table(1, j)     = arraySum(j)
         partition(1,j) = j
      enddo
      do i =1, k
         table(i,1)  = array(1)
      enddo
      do i = 2, k ! partitions
         do j = 2, n ! array element

            best = arraySum(n) + 1 ! or the max int
            ! the ith partition in front of p
            do p = 1, j
               tmp_max = max(table(i-1,p), arraySum(j)-arraySum(p))
               if (tmp_max < best) then
                  best = tmp_max
                  pos = p
               endif
            enddo
            table(i,j) = best
            partition(i,j) = pos
         enddo
      enddo

      ! trace back the partition
      j = n
      do i = k, 2, -1
         distribute(i) = j - partition(i,j)
         j = partition(i,j)
      enddo
      distribute(1) = j
block
      ! verifing, sanity check
      integer :: s1, s2
      if (sum(distribute) /= n) then
         err_msg = 'wrong distribution'
         call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)         
      end if
      s1 = 1
      do i =1, k
         s2 = s1+distribute(i) -1
         best = sum(array(s1:s2))
         if (best > table(k,n)) print*, "hmmm, wrong"
         s1 = s2+1
      enddo
end block

      print*, "Average : ", arraySum(n)/(k*1.0)
      print*, "Worst   : ", table(k,n)
      deallocate(table, arraySum, partition)
    end subroutine equal_partition
    
  end subroutine optimize_latlon
  
  ! ********************************************************************
  !
  ! subroutine to optimize the 2d domain decomposition (processor layout NX-by-NY)
  !
  ! Extends optimize_latlon() from a 1d layout (N_proc-by-1 or 1-by-N_proc) to a 2d layout
  ! with N_proc = NX*NY processors (or tasks), excl. OSERVER tasks:
  !   - the domain is cut into NX stripes in the i (longitude) direction and
  !      NY stripes in the j (latitude) direction
  !   - each stripe must be at least two grid cells thick
  !   - the stripes are chosen such that the maximum number of land *tiles* per process
  !      is minimized (load balance):
  !        * for given i stripes, the optimal j stripes (and, for cube-sphere, the optimal 
  !          no. of j stripes per face) are computed exactly, and vice versa
  !        * local search on the i and j stripe boundaries, starting from several initial 
  !          guesses and random perturbations (iterated local search, reproducible)
  !   - NOTE: The decomposition is a tensor product of the i and j stripes (MAPL/ESMF 
  !      convention; for cube-sphere, the i stripes are also the same on all faces).
  !      Because land tiles are distributed very unevenly, the load balance of a 2d
  !      decomposition is typically worse than that of a 1d decomposition with the same
  !      number of processes.
  !
  ! For lat-lon and EASE grid tile spaces:
  !   - IMS(k), k=1:NX, IMS(k)>=2, is written into file IMS.rc
  !   - JMS(k), k=1:NY, JMS(k)>=2, is written into file JMS.rc
  ! For cube-sphere grid tile spaces:
  !   - NY must be a multiple of 6 (MAPL convention)
  !   - the NY stripes are distributed among the 6 faces (at least 1 stripe per face), and
  !      a process never has grid cells from more than one face
  !   - IMS(k), k=1:NX, IMS(k)>=2, is the same for all faces (MAPL convention) and is
  !      written as GEOSldas.IMS into optimized_file
  !   - JMS(k), k=1:NY, JMS(k)>=2, is written face by face into file JMS.rc
  !
  !         cube-sphere           lat-lon/EASE
  ! ---------------------------------------------------
  ! NX:     NX                    NX
  ! NY:     NY                    NY
  !         IMS (rc), JMS.rc      IMS.rc, JMS.rc
  
  subroutine optimize_latlon_2d(fname_tilefile, NX_string, NY_string, optimized_file, run_dir, types)
    
    character(*),           intent(in) :: fname_tilefile  ! file name (with path) of tile file (*.til)
    character(*),           intent(in) :: NX_string       ! *string* w/ no. of processors in i direction
    character(*),           intent(in) :: NY_string       ! *string* w/ no. of processors in j direction
    character(*),           intent(in) :: optimized_file  
    character(*),           intent(in) :: run_dir  
    integer,      optional, intent(in) :: types(:)

    ! local variables
    integer, parameter :: min_width = 2   ! min no. of grid cells per process in each direction
    integer, parameter :: max_iter    = 20    ! max iterations of local search
    integer, parameter :: max_perturb = 50    ! max no. of random perturbations
    integer, parameter :: max_fail    = 10    ! stop after max_fail perturbations w/o improvement

    integer :: NX, NY, N_lon, N_lat, ni, nj, i0, n_zones, L, max_rows
    integer :: n, i, j, k, z, s1, istart, b, best, maxload, total_tile, lower_bound, amp, d, n_fail
    integer(kind=8) :: seed
    integer, allocatable :: typs(:), II(:), JJ(:), ti(:), tj(:), tile_types(:)
    integer, allocatable :: colW(:,:), rowW(:,:), xb(:), yb(:), Pi(:,:), Pj(:,:)
    integer, allocatable :: IMS(:), JMS(:), best_IMS(:), best_JMS(:)
    integer, allocatable :: zone_rows(:), best_zone_rows(:), zone_land(:)
    integer, allocatable :: local_tile(:,:)
    logical :: isCS, isEASE, use_prefix
    character(len=128) :: gridname
    character(len=:), allocatable :: IMS_file, JMS_file
    character(len=*), parameter :: Iam = 'optimize_latlon_2d'
    character(len=400)          :: err_msg

    ! -----------------------------

    read (NX_string,*) NX
    read (NY_string,*) NY

    if (present(types)) then
       tile_types = types
    else
       tile_types = [MAPL_LAND]
    endif

    call read_tile_types_ij(fname_tilefile, gridname, N_lon, N_lat, typs, II, JJ)

    isCS   = (index(gridname,"CF")   /= 0)
    isEASE = (index(gridname,"EASE") /= 0)

    ni = N_lon
    nj = N_lat

    if (isCS) then
       ! cube-sphere: e.g., N_lon=180, N_lat=1080 for c180
       if (nj/6 /= ni) then
          err_msg = 'wrong im, jm'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       end if
       n_zones = 6        ! a "zone" is a cube face
       L       = ni       ! no. of grid cells in j direction per zone
    else
       n_zones = 1
       L       = nj
    endif

    ! EASE grid indices are 0-based
    i0 = 1
    if (isEASE) i0 = 0

    ! keep only tiles of requested types; convert to 1-based grid indices

    total_tile = count([(any(tile_types == typs(n)), n=1,size(typs))])
    allocate(ti(total_tile), tj(total_tile))
    k = 0
    do n = 1, size(typs)
       if (any(tile_types == typs(n))) then
          k = k + 1
          ti(k) = II(n) - i0 + 1
          tj(k) = JJ(n) - i0 + 1
       endif
    enddo
    deallocate(typs, II, JJ)

    if (any(ti < 1) .or. any(ti > ni) .or. any(tj < 1) .or. any(tj > nj)) then
       err_msg = 'tile (i,j) index outside of grid'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    endif

    print*, "total tiles: ", total_tile

    ! check processor layout

    ! MAPL currently assumes that NY is a multiple of 6 for cube-sphere grids
    if (isCS .and. mod(NY,6) /= 0) then
       err_msg = 'NY must be a multiple of 6 for cube-sphere grid'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    endif

    max_rows = L/min_width

    if (NX < 1 .or. NY < n_zones) then
       err_msg = 'NX or NY too small'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    endif
    if (NX*min_width > ni) then
       err_msg = 'Each processor must have at least 2 cells in i direction. Request smaller NX.'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    endif
    if (NY > n_zones*max_rows) then
       err_msg = 'Each processor must have at least 2 cells in j direction. Request smaller NY.'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    endif

    print*, "NX, NY: ", NX, NY

    allocate(zone_rows(n_zones), zone_land(n_zones))
    do z = 1, n_zones
       zone_land(z) = count( tj > (z-1)*L .and. tj <= z*L )
    enddo

    allocate(IMS(NX), JMS(NY), xb(ni), yb(nj))
    allocate(rowW(nj, NX), colW(ni, NY))

    ! prefix sums of the no. of tiles along i for each j line (Pi) and along j for each
    ! i line (Pj), used to quickly compute the no. of tiles of each j (i) line within each
    ! i (j) stripe (skipped if too large)

    use_prefix = (real(ni+1)*real(nj+1) <= 1.25e8)
    if (use_prefix) then
       allocate(Pi(nj, 0:ni), source=0)
       allocate(Pj(ni, 0:nj), source=0)
       do n = 1, total_tile
          Pi(tj(n), ti(n)) = Pi(tj(n), ti(n)) + 1
          Pj(ti(n), tj(n)) = Pj(ti(n), tj(n)) + 1
       enddo
       do i = 1, ni
          Pi(:,i) = Pi(:,i) + Pi(:,i-1)
       enddo
       do j = 1, nj
          Pj(:,j) = Pj(:,j) + Pj(:,j-1)
       enddo
    endif

    ! lower bound for the max no. of tiles per process:
    !   average no. of tiles per process, and for cube-sphere each face must have at least
    !   one j stripe, i.e., each face has at most NY-5 j stripes
    lower_bound = ceiling(real(total_tile)/real(NX*NY))
    if (n_zones > 1) then
       do z = 1, n_zones
          lower_bound = max(lower_bound, ceiling(real(zone_land(z))/real(NX*min(max_rows,NY-n_zones+1))))
       enddo
    endif

    ! minimize the maximum no. of tiles per process (load balance)
    !
    ! starting from different initial i stripes:
    !   1: i stripes with balanced no. of tiles (as in 1d decomposition)
    !   2: i stripes of equal width
    ! followed by random perturbations of the best i stripes found so far 
    ! (iterated local search)

    best   = huge(1)
    n_fail = 0
    seed   = 20240101_8

    do istart = 1, 2+max_perturb

       if (best <= lower_bound) exit

       select case (istart)
       case (1)
          colW(:,1) = 0
          do n = 1, total_tile
             colW(ti(n),1) = colW(ti(n),1) + 1
          enddo
          call minmax_partition(colW(:,1:1), IMS, min_width, b)
       case (2)
          IMS = ni/NX
          IMS(1:mod(ni,NX)) = IMS(1:mod(ni,NX)) + 1
       case default
          IMS = best_IMS
          do k = 1, NX-1
             ! shift boundary between i stripes k and k+1 by a random no. of cells
             amp = max(1, (IMS(k)+IMS(k+1))/4)
             d   = random_int(-amp, amp)
             d   = max(d, min_width - IMS(k))
             d   = min(d, IMS(k+1) - min_width)
             IMS(k)   = IMS(k)   + d
             IMS(k+1) = IMS(k+1) - d
          enddo
       end select

       call improve_decomposition(IMS, JMS, zone_rows, maxload)

       if (maxload < best) then
          if (istart > 2) print*, "perturbation, max tiles per process: ", istart-2, maxload
          best           = maxload
          best_IMS       = IMS
          best_JMS       = JMS
          best_zone_rows = zone_rows
          n_fail         = 0
       else if (istart > 2) then
          n_fail = n_fail + 1
          if (n_fail >= max_fail) exit
       endif

       if (istart <= 2) print*, "initial guess, max tiles per process: ", istart, maxload

    enddo

    IMS       = best_IMS
    JMS       = best_JMS
    zone_rows = best_zone_rows

    ! verify the decomposition

    if (sum(IMS) /= ni .or. any(IMS < min_width)) then
       err_msg = 'wrong domain distribution in i direction'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    endif
    if (any(JMS < min_width)) then
       err_msg = 'wrong domain distribution in j direction'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    endif
    ! each zone (cube face) must be covered exactly by its j stripes
    s1 = 0
    do z = 1, n_zones
       if (sum(JMS(s1+1:s1+zone_rows(z))) /= L) then
          err_msg = 'one or more processes may have tiles from two or more faces'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       endif
       s1 = s1 + zone_rows(z)
    enddo

    call widths_to_blocks(IMS, xb)
    call widths_to_blocks(JMS, yb)
    allocate(local_tile(NX,NY), source=0)
    do n = 1, total_tile
       local_tile(xb(ti(n)), yb(tj(n))) = local_tile(xb(ti(n)), yb(tj(n))) + 1
    enddo

    if (sum(local_tile) /= total_tile) then
       err_msg = 'wrong distribution'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    endif

    print*, "Average tiles per process: ", real(total_tile)/real(NX*NY)
    print*, "Max     tiles per process: ", maxval(local_tile)
    print*, "Min     tiles per process: ", minval(local_tile)
    print*, "Lower bound of max tiles : ", lower_bound
    print*, "Load balance (avg/max)   : ", real(total_tile)/real(NX*NY)/real(max(maxval(local_tile),1))
    print*, "IMS: ", IMS
    print*, "JMS: ", JMS
    if (isCS) print*, "j stripes per face: ", zone_rows

    ! write output

    if (isCS) then

       open(10,file=optimized_file,action='write')
       write(10,'(A)')    "GEOSldas.GRIDNAME:  " // trim(gridname)
       write(10,'(A)')    "GEOSldas.GRID_TYPE:  Cubed-Sphere"
       write(10,'(A)')    "GEOSldas.NF:  6"
       write(10,'(A,I6)') "GEOSldas.IM_WORLD: ", ni
       write(10,'(A)')    "GEOSldas.LM:   1"
       write(10,'(A,I5)') "NX: ", NX
       write(10,'(A,I5)') "NY: ", NY
       write(10,'(A,*(I6))') "GEOSldas.IMS: ", IMS
       write(10,'(A)')    "GEOSldas.JMS_FILE:    JMS.rc"
       close(10)

       JMS_file = trim(run_dir)//"/JMS.rc"
       open(10,file=JMS_file ,action='write')
       write(10,'(I5,I5)') NY, maxval(zone_rows)
       do n = 1, NY
          write(10,'(I8)') JMS(n)
       enddo
       close(10)

    else

       if (index(gridname, 'SMAP') /=0 ) then
          gridname = trim(adjustl(gridname))
          gridname = gridname(6:)
          gridname(7:7) = '_' ! replace '-' with '_'
       endif

       open(10,file=optimized_file, action='write')
       write(10,'(A)')    "GEOSldas.GRID_TYPE:  EASE"
       write(10,'(A)')    "GEOSldas.GRIDNAME:   "//trim(gridname)
       write(10,'(A)')    "GEOSldas.LM:         1"
       write(10,'(A)')    "GEOSldas.POLE:       XY"
       write(10,'(A)')    "GEOSldas.DATELINE:   DE"
       write(10,'(A,I6)') "GEOSldas.IM_WORLD:   ", N_lon
       write(10,'(A,I6)') "GEOSldas.JM_WORLD:   ", N_lat
       write(10,'(A,I5)') "NX:                  ", NX
       write(10,'(A,I5)') "NY:                  ", NY
       write(10,'(A)')    "GEOSldas.IMS_FILE:   IMS.rc"
       write(10,'(A)')    "GEOSldas.JMS_FILE:   JMS.rc"
       close(10)

       IMS_file = trim(run_dir)//"/IMS.rc"
       open(10,file=IMS_file,action='write')
       write(10,'(I5)') NX
       do n = 1, NX
          write(10,'(I8)') IMS(n)
       enddo
       close(10)

       JMS_file = trim(run_dir)//"/JMS.rc"
       open(10,file=JMS_file,action='write')
       write(10,'(I5)') NY
       do n = 1, NY
          write(10,'(I8)') JMS(n)
       enddo
       close(10)

    endif

  contains

    ! ---------------------------------------------------

    integer function random_int(lo, hi)

      ! reproducible pseudo-random integer in [lo,hi] (linear congruential generator)

      integer, intent(in) :: lo, hi

      seed       = mod(1103515245_8*seed + 12345_8, 2147483648_8)
      random_int = lo + int(mod(seed/65536_8, int(hi-lo+1,8)))

    end function random_int

    ! ---------------------------------------------------

    subroutine improve_decomposition(IMS, JMS, zr, F)

      ! starting from i stripes IMS, minimize the max no. of tiles per process F by
      ! alternating optimization of i and j stripes and local search on the i stripes

      integer, intent(inout) :: IMS(:)
      integer, intent(out)   :: JMS(:), zr(:), F

      integer :: trial_IMS(size(IMS)), trial_JMS(size(JMS)), trial_zr(size(zr))
      integer :: Ft, b, t, d, sgn, iter, z, s
      logical :: improved

      call rows_given_cols(IMS, JMS, zr, F)

      do iter = 1, max_iter

         if (F <= lower_bound) exit

         improved = .false.

         ! i stripes given j stripes

         call cols_given_rows(JMS, trial_IMS, b, F-1)
         if (b < F) then
            call rows_given_cols(trial_IMS, trial_JMS, trial_zr, Ft, F-1)
            if (Ft < F) then
               IMS = trial_IMS ; JMS = trial_JMS ; zr = trial_zr ; F = Ft
               improved = .true.
            endif
         endif

         ! local search: shift the boundary between i stripes t and t+1 by +/-1, 2, 4, ...
         ! cells, with optimal j stripes for each trial

         do t = 1, size(IMS)-1
            d = 1
            do while (d < max(IMS(t), IMS(t+1)))
               do sgn = -1, 1, 2
                  trial_IMS      = IMS
                  trial_IMS(t)   = IMS(t)   + sgn*d
                  trial_IMS(t+1) = IMS(t+1) - sgn*d
                  if (min(trial_IMS(t), trial_IMS(t+1)) < min_width) cycle
                  call rows_given_cols(trial_IMS, trial_JMS, trial_zr, Ft, F-1)
                  if (Ft < F) then
                     IMS = trial_IMS ; JMS = trial_JMS ; zr = trial_zr ; F = Ft
                     improved = .true.
                  endif
               enddo
               d = 2*d
            enddo
         enddo

         ! local search: shift the boundary between j stripes t and t+1 (of the same face) by
         ! +/-1, 2, 4, ... cells, with optimal i stripes for each trial

         z = 1
         s = zr(1)      ! last j stripe of face z
         do t = 1, size(JMS)-1
            if (t == s) then
               ! j stripes t and t+1 are on different faces
               z = z + 1
               s = s + zr(z)
               cycle
            endif
            d = 1
            do while (d < max(JMS(t), JMS(t+1)))
               do sgn = -1, 1, 2
                  trial_JMS      = JMS
                  trial_JMS(t)   = JMS(t)   + sgn*d
                  trial_JMS(t+1) = JMS(t+1) - sgn*d
                  if (min(trial_JMS(t), trial_JMS(t+1)) < min_width) cycle
                  call cols_given_rows(trial_JMS, trial_IMS, Ft, F-1)
                  if (Ft < F) then
                     IMS = trial_IMS ; JMS = trial_JMS ; F = Ft
                     improved = .true.
                  endif
               enddo
               d = 2*d
            enddo
         enddo

         if (.not. improved) exit

      enddo

    end subroutine improve_decomposition

    ! ---------------------------------------------------

    subroutine rows_given_cols(IMS, JMS, zr, F, upper)

      ! optimal j stripes JMS (and, for cube-sphere, optimal no. of j stripes per face zr) 
      ! for given i stripes IMS; F is the resulting max no. of tiles per process
      !
      ! If upper is present, only decompositions with F <= upper are of interest; if there
      ! is none, F=upper+1 is returned and JMS, zr are undefined.

      integer, intent(in)           :: IMS(:)
      integer, intent(out)          :: JMS(:), zr(:), F
      integer, intent(in), optional :: upper

      integer :: z, s, j, lo, hi, mid, b
      integer :: fmin(n_zones), fmax(n_zones)
      integer, allocatable :: Pz(:,:,:)

      call build_rowW(IMS)

      if (n_zones == 1) then
         zr(1) = size(JMS)
         call minmax_partition(rowW, JMS, min_width, F, upper)
         return
      endif

      ! prefix sums along j for each face
      allocate(Pz(size(IMS), 0:L, n_zones))
      do z = 1, n_zones
         Pz(:,0,z) = 0
         do j = 1, L
            Pz(:,j,z) = Pz(:,j-1,z) + rowW((z-1)*L+j,:)
         enddo
      enddo

      ! bisection on the max load: the smallest load for which the NY j stripes can be
      ! distributed among the faces, i.e., sum(fmin) <= NY <= sum(fmax), where fmin/fmax is
      ! the min/max no. of j stripes of a face for the given max load

      lo = 0
      hi = maxval(Pz(:,L,:))

      if (present(upper)) then
         if (upper < hi) then
            if (.not. faces_feasible(Pz, upper, min_width, NY)) then
               F = upper + 1
               return
            endif
            hi = upper
         endif
      endif

      do while (lo < hi)
         mid = lo + (hi-lo)/2
         if (faces_feasible(Pz, mid, min_width, NY)) then
            hi = mid
         else
            lo = mid + 1
         endif
      enddo

      do z = 1, n_zones
         call count_segments(Pz(:,:,z), lo, min_width, fmin(z), fmax(z))
      enddo
      zr = fmin

      ! remaining j stripes go to the faces with the most tiles per stripe
      do while (sum(zr) < NY)
         z = maxloc(real(zone_land)/real(zr), DIM=1, MASK = zr < fmax)
         zr(z) = zr(z) + 1
      enddo

      F = 0
      s = 0
      do z = 1, n_zones
         call minmax_partition(rowW((z-1)*L+1:z*L,:), JMS(s+1:s+zr(z)), min_width, b)
         F = max(F, b)
         s = s + zr(z)
      enddo

    end subroutine rows_given_cols


    ! ---------------------------------------------------

    subroutine cols_given_rows(JMS, IMS, F, upper)

      ! optimal i stripes IMS (same for all faces) for given j stripes JMS
      ! (see minmax_partition for upper)

      integer, intent(in)           :: JMS(:)
      integer, intent(out)          :: IMS(:), F
      integer, intent(in), optional :: upper

      integer :: n, y, s

      if (use_prefix) then
         s = 0
         do y = 1, size(JMS)
            colW(:,y) = Pj(:,s+JMS(y)) - Pj(:,s)
            s = s + JMS(y)
         enddo
      else
         call widths_to_blocks(JMS, yb)
         colW = 0
         do n = 1, total_tile
            colW(ti(n), yb(tj(n))) = colW(ti(n), yb(tj(n))) + 1
         enddo
      endif
      call minmax_partition(colW, IMS, min_width, F, upper)

    end subroutine cols_given_rows

    ! ---------------------------------------------------

    subroutine build_rowW(IMS)

      ! rowW(j,x): no. of tiles of j line within i stripe x

      integer, intent(in) :: IMS(:)

      integer :: n, x, s

      if (use_prefix) then
         s = 0
         do x = 1, size(IMS)
            rowW(:,x) = Pi(:,s+IMS(x)) - Pi(:,s)
            s = s + IMS(x)
         enddo
      else
         call widths_to_blocks(IMS, xb)
         rowW = 0
         do n = 1, total_tile
            rowW(tj(n), xb(ti(n))) = rowW(tj(n), xb(ti(n))) + 1
         enddo
      endif

    end subroutine build_rowW

    ! ---------------------------------------------------

    subroutine widths_to_blocks(widths, blk)

      ! map each grid index to the stripe (block) that contains it

      integer, intent(in)  :: widths(:)
      integer, intent(out) :: blk(:)

      integer :: m, s

      s = 0
      do m = 1, size(widths)
         blk(s+1:s+widths(m)) = m
         s = s + widths(m)
      enddo

    end subroutine widths_to_blocks

  end subroutine optimize_latlon_2d

  ! ********************************************************************

  subroutine minmax_partition(W, widths, min_width, bottleneck, upper)

    ! Partition the n=size(W,1) lines of W into k=size(widths) contiguous segments, each at
    ! least min_width lines wide, such that the maximum (across segments and across the
    ! m=size(W,2) blocks) of the segment sums of W(:,block) is minimized.
    !
    ! Exact.  Requires W>=0.  Bisection on the bottleneck value; for a given value, the range 
    ! of feasible no. of segments is computed with dynamic programming (count_segments), and
    ! the partition with exactly k segments is obtained with partition_k.
    !
    ! If upper is present, only partitions with bottleneck <= upper are of interest; if there
    ! is none, bottleneck=upper+1 is returned and widths is undefined.

    integer, intent(in)           :: W(:,:)
    integer, intent(out)          :: widths(:)
    integer, intent(in)           :: min_width
    integer, intent(out)          :: bottleneck
    integer, intent(in), optional :: upper

    integer, allocatable :: P(:,:)
    integer :: n, m, k, j, lo, hi, mid
    logical :: ok
    character(len=*), parameter :: Iam = 'minmax_partition'
    character(len=400)          :: err_msg

    n = size(W,1)
    m = size(W,2)
    k = size(widths)

    if (k < 1 .or. n < k*min_width) then
       err_msg = 'too many partitions for the number of grid cells'
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
    endif

    ! prefix sums, P(:,j) = sum of lines 1:j
    allocate(P(m,0:n))
    P(:,0) = 0
    do j = 1, n
       P(:,j) = P(:,j-1) + W(j,:)
    enddo

    lo = 0
    hi = maxval(P(:,n))

    if (present(upper)) then
       if (upper < hi) then
          if (.not. k_in_range(upper)) then
             bottleneck = upper + 1
             return
          endif
          hi = upper
       endif
    endif

    do while (lo < hi)
       mid = lo + (hi-lo)/2
       if (k_in_range(mid)) then
          hi = mid
       else
          lo = mid + 1
       endif
    enddo

    call partition_k(P, lo, min_width, widths, ok)

    if (.not. ok) then
       ! not all no. of segments between the min and max no. of segments are feasible (rare);
       ! continue bisection with exact test for k segments
       hi = maxval(P(:,n))
       if (present(upper)) hi = min(hi, upper)
       lo = lo + 1
       do while (lo < hi)
          mid = lo + (hi-lo)/2
          call partition_k(P, mid, min_width, widths, ok)
          if (ok) then
             hi = mid
          else
             lo = mid + 1
          endif
       enddo
       call partition_k(P, lo, min_width, widths, ok)
       if (.not. ok) then
          if (present(upper)) then
             bottleneck = upper + 1
             return
          endif
          err_msg = 'partition failed'
          call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
       endif
    endif

    bottleneck = lo

  contains

    logical function k_in_range(B)
      integer, intent(in) :: B
      integer :: fmin, fmax
      call count_segments(P, B, min_width, fmin, fmax)
      k_in_range = (fmin <= k .and. k <= fmax)
    end function k_in_range

  end subroutine minmax_partition

  ! ********************************************************************

  logical function faces_feasible(Pz, B, min_width, NY)

    ! cube-sphere: NY j stripes can be distributed among the faces with max load B, i.e.,
    ! sum(fmin) <= NY <= sum(fmax), where fmin/fmax is the min/max no. of j stripes of
    ! a face for max load B

    integer, intent(in) :: Pz(:,0:,:)   ! prefix sums along j for each face, Pz(1:m,0:L,1:6)
    integer, intent(in) :: B
    integer, intent(in) :: min_width
    integer, intent(in) :: NY

    integer :: z, smin, smax, fmin, fmax

    smin = 0
    smax = 0
    do z = 1, size(Pz,3)
       call count_segments(Pz(:,:,z), B, min_width, fmin, fmax)
       smin = smin + fmin
       smax = smax + max(fmax,0)
       if (fmax < 0 .or. smin > NY) then
          faces_feasible = .false.
          return
       endif
    enddo
    faces_feasible = (smin <= NY .and. NY <= smax)

  end function faces_feasible

  ! ********************************************************************

  subroutine max_reach(P, B, g)

    ! g(s): last line e such that the segment s:e does not exceed B in any block
    ! (g(s)=s-1 if line s alone exceeds B); g is non-decreasing

    integer, intent(in)  :: P(:,0:)   ! prefix sums, P(1:m,0:n)
    integer, intent(in)  :: B
    integer, intent(out) :: g(:)

    integer :: n, s, e

    n = size(P,2) - 1
    e = 0
    do s = 1, n
       e = max(e, s-1)
       do while (e < n)
          if (any(P(:,e+1) - P(:,s-1) > B)) exit
          e = e + 1
       enddo
       g(s) = e
    enddo

  end subroutine max_reach

  ! ********************************************************************

  subroutine count_segments(P, B, min_width, fmin, fmax)

    ! Minimum (fmin) and maximum (fmax) no. of contiguous segments, each at least min_width
    ! lines wide, of the n lines with prefix sums P such that no segment exceeds B in any
    ! block.  fmin=n+1 and fmax=-1 if impossible.
    !
    ! Dynamic programming over the end line e of segments; segment s:e is valid if
    ! s0(e) <= s <= e-min_width+1, where s0(e) is the first s with g(s)>=e.  The window
    ! minimum/maximum is computed with monotone queues, i.e., O(n) operations.

    integer, intent(in)  :: P(:,0:)   ! prefix sums, P(1:m,0:n)
    integer, intent(in)  :: B
    integer, intent(in)  :: min_width
    integer, intent(out) :: fmin, fmax

    integer, allocatable :: g(:), lmin(:), lmax(:), qmin(:), qmax(:)
    integer :: n, e, q, s0, hmin, tmin, hmax, tmax

    n = size(P,2) - 1

    allocate(g(n), lmin(0:n), lmax(0:n), qmin(n+1), qmax(n+1))
    call max_reach(P, B, g)

    lmin    = n + 1     ! unreachable
    lmax    = -1        ! unreachable
    lmin(0) = 0
    lmax(0) = 0

    hmin = 1 ; tmin = 0
    hmax = 1 ; tmax = 0
    s0   = 1

    do e = min_width, n

       ! candidate end of previous segment q=s-1 with s=e-min_width+1
       q = e - min_width
       if (lmin(q) <= n) then
          do while (tmin >= hmin)
             if (lmin(qmin(tmin)) < lmin(q)) exit
             tmin = tmin - 1
          enddo
          tmin = tmin + 1 ; qmin(tmin) = q
       endif
       if (lmax(q) >= 0) then
          do while (tmax >= hmax)
             if (lmax(qmax(tmax)) > lmax(q)) exit
             tmax = tmax - 1
          enddo
          tmax = tmax + 1 ; qmax(tmax) = q
       endif

       do while (s0 <= n)
          if (g(s0) >= e) exit
          s0 = s0 + 1
       enddo

       ! remove q < s0-1
       do while (hmin <= tmin)
          if (qmin(hmin) >= s0-1) exit
          hmin = hmin + 1
       enddo
       do while (hmax <= tmax)
          if (qmax(hmax) >= s0-1) exit
          hmax = hmax + 1
       enddo

       if (hmin <= tmin) lmin(e) = lmin(qmin(hmin)) + 1
       if (hmax <= tmax) lmax(e) = lmax(qmax(hmax)) + 1

    enddo

    fmin = lmin(n)
    fmax = lmax(n)

  end subroutine count_segments

  ! ********************************************************************

  subroutine partition_k(P, B, min_width, widths, ok)

    ! Partition of the n lines with prefix sums P into exactly k=size(widths) contiguous 
    ! segments, each at least min_width lines wide, such that no segment exceeds B in 
    ! any block.  ok=.false. if impossible.  Dynamic programming, O(k*n) operations.

    integer, intent(in)  :: P(:,0:)   ! prefix sums, P(1:m,0:n)
    integer, intent(in)  :: B
    integer, intent(in)  :: min_width
    integer, intent(out) :: widths(:)
    logical, intent(out) :: ok

    integer, allocatable :: g(:), s0(:), C(:)
    logical, allocatable :: reach(:,:)
    integer :: n, k, e, ip, q, s, lo, hi

    n = size(P,2) - 1
    k = size(widths)

    allocate(g(n), s0(n), C(-1:n), reach(0:n,0:k))
    call max_reach(P, B, g)

    ! s0(e): first s with g(s) >= e  (n+1 if none)
    s = 1
    do e = 1, n
       do while (s <= n)
          if (g(s) >= e) exit
          s = s + 1
       enddo
       s0(e) = s
    enddo

    ! reach(e,ip): lines 1:e can be partitioned into ip valid segments
    reach      = .false.
    reach(0,0) = .true.
    do ip = 1, k
       C(-1) = 0
       do q = 0, n
          C(q) = C(q-1)
          if (reach(q,ip-1)) C(q) = C(q) + 1
       enddo
       do e = min_width, n
          lo = s0(e) - 1
          hi = e - min_width
          if (lo <= hi) reach(e,ip) = (C(hi) - C(lo-1) > 0)
       enddo
    enddo

    ok = reach(n,k)
    if (.not. ok) return

    ! trace back
    e = n
    do ip = k, 1, -1
       do q = e - min_width, s0(e) - 1, -1
          if (reach(q,ip-1)) exit
       enddo
       widths(ip) = e - q
       e = q
    enddo

  end subroutine partition_k

  ! ********************************************************************

  subroutine read_tile_types_ij(fname_tilefile, gridname, N_lon, N_lat, typs, II, JJ)

    ! read tile type and (i,j) grid indices of all tiles from tile file (ASCII or nc4)

    character(*),         intent(in)  :: fname_tilefile
    character(*),         intent(out) :: gridname
    integer,              intent(out) :: N_lon, N_lat
    integer, allocatable, intent(out) :: typs(:), II(:), JJ(:)

    integer :: n_tiles, n_grids, file_type, status, n, IM(2), JM(2)
    integer, allocatable :: iTable(:,:)
    character(len=128) :: GNames(2)
    character(len=256) :: tmpLine
    real    :: tmpreal
    logical :: file_exist
    character(len=*), parameter :: Iam = 'read_tile_types_ij'
    character(len=400)          :: err_msg

    inquire(file=trim(fname_tilefile),exist=file_exist)
    if( .not. file_exist) then
       err_msg = 'tile file does not exist: ' //trim(fname_tilefile)
       call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)       
    end if

    call MAPL_NCIOGetFileType(trim(fname_tilefile), file_type, rc=status)

    if (file_type == MAPL_FILETYPE_NC4) then

       call MAPL_ReadTilingNC4(trim(fname_tilefile), GridName=GNames, im=IM, jm=JM, n_Grids=n_grids, n_tiles=n_tiles, &
                               iTable=iTable, rc=status)
       gridname = GNames(1)
       N_lon    = IM(1)
       N_lat    = JM(1)
       typs     = iTable(:,0)
       II       = iTable(:,2)
       JJ       = iTable(:,3)

    else

       open (10, file=trim(fname_tilefile), form='formatted', action='read')
       read (10,*) n_tiles
       read (10,*) n_grids
       read (10,*) gridname
       read (10,*) N_lon
       read (10,*) N_lat

       allocate(typs(n_tiles), II(n_tiles), JJ(n_tiles))

       ! skip info of second (ocean) grid; some EASE *.til files state "n_grids=1" but
       ! still include the three header lines of the second grid (see correctEase())
       read (10,'(A)') tmpLine
       if (n_grids == 2 .or. index(tmpLine,'OCEAN') /= 0) then
          read (10,*)
          read (10,*)
          read (10,'(A)') tmpLine
       endif

       read (tmpLine,*) typs(1), tmpreal, tmpreal, tmpreal, II(1), JJ(1)
       do n = 2, n_tiles
          read (10,*)   typs(n), tmpreal, tmpreal, tmpreal, II(n), JJ(n)
       enddo
       close(10)

    endif

  end subroutine read_tile_types_ij

  ! ********************************************************************
  
  subroutine convert_pert_rst(pfile_name,pfile_nc4,in_path,exp_id)
    
    character(*),intent(in) :: pfile_name
    character(*),intent(in) :: in_path
    character(*),intent(in) :: exp_id
    character(*),intent(in) :: pfile_nc4
    
    integer :: N_tiles_land_f,N_lon,N_lat,N_lonf,N_latf
    integer :: N_force_pert,N_progn_pert
    integer,pointer :: f2g(:)
    
    type(tile_coord_type), dimension(:), pointer :: tile_coord_f => null()
    
    type(grid_def_type) :: pert_grid_g
    type(grid_def_type) :: pert_grid_f 
    integer :: RC,istat
    integer,allocatable :: Pert_rseed(:)
    real,allocatable :: Force_pert_ntrmdt_f(:,:,:)
    real,allocatable :: Progn_pert_ntrmdt_f(:,:,:)
    
    call io_domain_files('r',in_path, trim(exp_id),N_tiles_land_f,f2g,tile_coord_f,pert_grid_g,pert_grid_f,RC) 

    N_lon = pert_grid_g%N_lon
    N_lat = pert_grid_g%N_lat
    N_lonf= pert_grid_f%N_lon
    N_latf= pert_grid_f%N_lat

    call i_pert_ldas(RC)

    call o_pert_GEOSldas(rc)

  contains 
    
    ! ***************************************************************************
    
    subroutine i_pert_ldas(rc)
      
      integer,intent(inout),optional :: rc
      
      integer :: nrandseed_tmp
      type(grid_def_type) :: pert_grid_f_tmp 
      character(len=*), parameter :: Iam = 'io_pert_rstrt'
      integer :: k
      real, allocatable :: real_tmp(:)
      
      open(10, file=pfile_name, convert='big_endian',form='unformatted', status='old', &
           action='read', iostat=istat)
      
      ! one additional header line (as of 21 May 2010)!!!
      
      call io_grid_def_type( 'r', 10, pert_grid_f_tmp )
      
      read (10) nrandseed_tmp, N_force_pert, N_progn_pert
      
      ! check whether entries in file match passed arguments
      ! (check does *not* include *_pert_param!)
      
      if ( (nrandseed_tmp          /= NRANDSEED) ) then !          .or.               &
         !     (N_force_pert_tmp       /= N_force_pert)         .or.               &
         !     (N_progn_pert_tmp       /= N_progn_pert) ) then
         stop 'pert.rstrt file not compatible (1)'
      end if
      
      allocate(Pert_rseed(NRANDSEED))
      allocate(Force_pert_ntrmdt_f(N_lonf,N_latf, N_Force_pert)) 
      allocate(Progn_pert_ntrmdt_f(N_lonf,N_latf, N_Progn_pert))
      
      if ( index(pert_grid_f%gridtype,'LatLon')/=0  .or.         &
           index(pert_grid_f%gridtype,'LATLON')/=0  .or.         &
           index(pert_grid_f%gridtype,'latlon')/=0       ) then
         
         if ( (pert_grid_f_tmp%N_lon  /= pert_grid_f%N_lon)    .or.            &
              (pert_grid_f_tmp%N_lat  /= pert_grid_f%N_lat)    .or.            &
              (abs(pert_grid_f_tmp%ll_lon - pert_grid_f%ll_lon) > 1e-4) .or.   &
              (abs(pert_grid_f_tmp%ll_lat - pert_grid_f%ll_lat) > 1e-4) .or.   &
              (abs(pert_grid_f_tmp%dlon   - pert_grid_f%dlon)   > 1e-4) .or.   &
              (abs(pert_grid_f_tmp%dlat   - pert_grid_f%dlat)   > 1e-4)      ) then
            stop 'pert.rstrt file not compatible (2)'
         end if
         
      else
         
         if ( index(pert_grid_f_tmp%gridtype,pert_grid_f%gridtype)==0  .or.   &
              (pert_grid_f_tmp%N_lon  /= pert_grid_f%N_lon)            .or.   &
              (pert_grid_f_tmp%N_lat  /= pert_grid_f%N_lat)            .or.   &
              (pert_grid_f_tmp%i_offg /= pert_grid_f%i_offg)           .or.   &
              (pert_grid_f_tmp%j_offg /= pert_grid_f%j_offg)                ) then
            stop 'pert.rstrt file not compatible (3)'
         end if
         
      end if
      
      ! reading
      read (10) Pert_rseed(:)
      allocate(real_tmp(N_lonf*N_latf))
      do k=1,N_force_pert
         !read (10) ((Force_pert_ntrmdt_f(i,j,k), i=1,N_lonf),j=1,N_latf)
         read (10) real_tmp(:)
         Force_pert_ntrmdt_f(:,:,k) = reshape(real_tmp,[N_lonf, N_latf])
      end do
      
      do k=1,N_progn_pert
         !read (10) ((Progn_pert_ntrmdt_f(i,j,k), i=1,N_lonf),j=1,N_latf)
         read (10) real_tmp(:)
         Progn_pert_ntrmdt_f(:,:,k) = reshape(real_tmp,[N_lonf, N_latf])
      end do
      
      close(10)
      deallocate(real_tmp)
      rc = 0
    end subroutine i_pert_ldas
    
    ! ********************************************************************
    
    subroutine o_pert_GEOSldas(rc)
      
      integer,intent(inout) :: rc

      integer :: NCFOutID, STATUS
      integer :: seeddim,latdim, londim, Nforce,NProgn
      integer :: dims(3), seedid,forceid,prognid        
      integer :: xstart, ystart
      integer :: shuffle, deflate, deflate_level
      real    :: fill_value
      
      fill_value = -9999. !1.0e+15
      shuffle = 1
      deflate = 1
      deflate_level = 2
      
      !1) create file
      status = NF90_CREATE (trim(pfile_nc4), NF90_NOCLOBBER + NF90_HDF5, NCFOutID)
      
      !2) define dims
      ! status = NF_DEF_DIM(NCFOutID, 'nprogn' , N_progn_pert_max, Nprogn)
      status = NF90_DEF_DIM(NCFOutID, 'nseed' , NRANDSEED, seeddim)
      status = NF90_DEF_DIM(NCFOutID, 'lat' , N_lat, latdim)
      status = NF90_DEF_DIM(NCFOutID, 'lon' , N_lon, londim)
      status = NF90_DEF_DIM(NCFOutID, 'nforce' , N_force_pert_max, Nforce)
      status = NF90_DEF_DIM(NCFOutID, 'nprogn' , N_progn_pert_max, Nprogn)
      
      ! 3) define vars
      status = NF90_DEF_VAR(NCFOutID,'pert_rseed',NF90_DOUBLE,seeddim,seedid)
      status = NF90_PUT_ATT(NCFOutID, seedid, 'long_name','perturbations_rseed')
      status = NF90_PUT_ATT(NCFOutID, seedid, 'units', '1')
      
      dims(1)= londim
      dims(2)= latdim
      dims(3)= Nforce
      
      status = NF90_DEF_VAR(NCFOutID,'fpert_ntrmdt',NF90_REAL, dims, forceid)
      !status = nf90_def_var_deflate(NCFOutID, forceid, shuffle, deflate, deflate_level)
      status = NF90_PUT_ATT(NCFOutID, forceid, 'long_name', 'force_pert_intermediate')
      status = NF90_PUT_ATT(NCFOutID, forceid, 'units', '1')
      status = nf90_put_att(NCFOutID, forceid, '_FillValue', fill_value)
      dims(1)= londim
      dims(2)= latdim
      dims(3)= Nprogn
      
      status = NF90_DEF_VAR(NCFOutID, 'ppert_ntrmdt', NF90_REAL, dims, prognid)
      !status = nf90_def_var_deflate(NCFOutID, prognid, shuffle, deflate, deflate_level)
      status = NF90_PUT_ATT(NCFOutID, prognid, 'long_name', 'progn_pert_intermediate')
      status = NF90_PUT_ATT(NCFOutID, prognid, 'units', '1')
      status = nf90_put_att(NCFOutID, prognid, '_FillValue', fill_value)
      
      
      status = nf90_enddef(NCFOutID)
      ! 4) writing
      
      status= NF90_PUT_VAR(NCFOutID,seedid ,real(Pert_rseed,kind=REAL64))
      
      xstart = 1 + pert_grid_f%i_offg
      ystart = 1 + pert_grid_f%j_offg
      
      ! will change to MAPL default 1.0e+15
      !do i = 1, N_lonf
      !   do j = 1, N_latf
      !      do k = 1, N_force_pert
      !         if (Force_pert_ntrmdt_f(i,j,k) < -9998) Force_pert_ntrmdt_f(i,j,k)=fill_value
      !      enddo
      !   enddo
      !enddo
      
      status= NF90_PUT_VAR(NCFOutID, forceid, Force_pert_ntrmdt_f, start=[xstart,ystart,1], &
           count=[N_lonf,N_latf,N_force_pert])
      
      ! will change to MAPL default 1.0e+15
      !do i = 1, N_lonf
      !   do j = 1, N_latf
      !      do k = 1, N_progn_pert
      !         if (Progn_pert_ntrmdt_f(i,j,k) < -9998) Progn_pert_ntrmdt_f(i,j,k)=fill_value
      !      enddo
      !   enddo
      !enddo
      
      status= NF90_PUT_VAR(NCFOutID, prognid, Progn_pert_ntrmdt_f, start=[xstart,ystart,1], &
           count=[N_lonf,N_latf,N_progn_pert])
      
      STATUS   = NF90_CLOSE (NCFOutID)
      
      deallocate(Force_pert_ntrmdt_f, Progn_pert_ntrmdt_f)
      
      rc = status
    end subroutine o_pert_GEOSldas
        
  end subroutine convert_pert_rst

  ! **************************************************************************************************
  
  subroutine LDAS_read_til_file( tile_file, catch_def_file, tile_grid_g, tile_coord_r, r2g, N_tiles_land_g, types )
    
    ! read tile information from *.til file
    !
    ! This subroutine:
    !  - is the GEOSldas version of the LDASsa subroutine read_til_file() and
    !  - was known as LDAS_read_land_tile() when in LDAS_TileCoordRoutines.F90.
    !
    ! inputs:
    !  tile_file      : *.til tile definition file (full path + name)
    !  catch_def_file : catchment.def file         (full path + name)
    !
    ! outputs:
    !  tile_grid_g    : parameters of tile definition grid
    !  tile_coord_r   : coordinates of tiles (see tile_coord_type),
    !                   implemented as pointer which is allocated in 
    !                   this subroutine
    !
    ! optional:
    !  r2g            : the restart domain id to the global id
    !  N_tiles_land_g : Number of *land* tiles in global domain

    ! "tile_id" is no longer read from *.til file and is now set in this 
    ! subroutine to match order of tiles in *.til file
    ! - reichle, 22 Aug 2013
    !
    ! improved documentation of bug in some EASE *.til files (header says n_grids=1 but has two grid defs)
    ! and minor clean-up
    ! - reichle,  2 Aug 2020
    !
    ! modified to accommodate additional tile types (landice)
    ! - wjiang, reichle, 30 Apr 2025
    !
    ! fixed "frac_cell" and units of "area" for nc4 tile file
    ! - amfox, 6 Nov 2026
    !
    ! -------------------------------------------------------------

    character(*),                                          intent(in)   :: tile_file
    character(*),                                          intent(in)   :: catch_def_file
    type(grid_def_type),                                   intent(inout):: tile_grid_g
    type(tile_coord_type), dimension(:),           pointer              :: tile_coord_r ! out
    integer,  intent(out)                                               :: N_tiles_land_g
    integer,               dimension(:),           pointer              :: r2g ! out
    integer,               dimension(:), optional                       :: types ! input

    ! locals
    type(tile_coord_type), dimension(:), allocatable :: tile_coord
    integer,               dimension(:), allocatable :: r2g_tmp  ! out

    real    :: ease_cell_area
    integer :: i, n_tiles, n_grids,tmpint1, tmpint2, tmpint3, tmpint4
    integer :: i_indg_offset, j_indg_offset, col_order
    integer :: n_lon, n_lat
    logical :: ease_grid, isNC4
    integer :: typ, k, file_type, status
    integer, dimension(:), allocatable :: tile_types
 
    character(256) :: tmpline
    character(128) :: gridname
    character(512) :: fname

    character(128) :: GNames(2)
    integer        :: IM(2), JM(2)
    integer, allocatable :: iTable(:,:)
    real(KIND=REAL64), allocatable :: rTable(:,:)

    character(len=*), parameter :: Iam = 'LDAS_read_til_file'

    ! ---------------------------------------------------------------

    i_indg_offset = 0
    j_indg_offset = 0
    
    if (present(types)) then
       tile_types = types
    else
       tile_types =[MAPL_LAND]    ! default is to include only land tiles
    endif

    ! read *.til file header 
    
    if (logit) write (logunit,'(400A)') trim(Iam), '(): reading from ' // trim(tile_file)

    ease_grid = .false.
    col_order = 0

    call MAPL_NCIOGetFileType(tile_file, file_type, rc=status)
    isNC4   = (file_type == MAPL_FILETYPE_NC4)

    if (isNC4) then

       call MAPL_ReadTilingNC4(tile_file, GridName=GNames, im=im, jm=jm, n_Grids=n_grids, n_tiles=n_tiles, &
                               iTable=iTable, rTable=rTable, rc=status)
       gridname = GNames(1)
       n_lon    = IM(1)
       n_lat    = JM(1)

       i =0
       allocate(r2g_tmp(n_tiles))
       do k = 1, n_tiles
         if (any(tile_types == iTable(k,0))) then
           i = i +1
           r2g_tmp(i) = k
         endif
       enddo
       allocate(r2g, source = r2g_tmp(1:i))
       allocate(tile_coord_r(i))
       deallocate(r2g_tmp)
    else
    
       open (10, file=trim(tile_file), form='formatted', action='read')
    
       read (10,*) n_tiles      ! number of all tiles in *.til file, incl non-land types
       read (10,*) n_grids          
       read (10,*) gridname        
       read (10,*) n_lon
       read (10,*) n_lat

       ! NOTE:
       !  There is a bug in at least some EASE *.til files through at least Icarus-NLv4.
       !  Affected files state "n_grids=1" in line 2 of the header, but the header still includes
       !  three additional lines for a second grid.
       !  LDAS pre-processing corrects for this bug through subroutine correctEase() in
       !  preprocess_LDAS.F90, which creates a second, corrected version of the *.til file during
       !  ldas_setup.  Here, this corrected *.til file is read!
       
       if(n_grids==2) then
          read (10,*)          ! some string describing ocean grid                   (?)
          read (10,*)          ! # ocean grid cells in longitude direction (N_i_ocn) (?)
          read (10,*)          ! # ocean grid cells in latitude direction (N_j_ocn)  (?)
       endif
       
    endif

    call LDAS_create_grid_g( gridname, n_lon, n_lat,                        &
            tile_grid_g, i_indg_offset, j_indg_offset, ease_cell_area )
       
    if (index(tile_grid_g%gridtype,'EASE')/=0)  ease_grid = .true.  ! 'EASEv1' or 'EASEv2'
    if (index(tile_grid_g%gridtype,'SiB2')/=0)  col_order=1         ! old bcs
    

    if (isNC4 ) then

       N_tiles_land_g  = count(iTable(:,0) == MAPL_LAND .or.  iTable(:,0) == (MAPL_LAND + ExcludeFromDomain))

       tile_coord_r(:)%typ     = iTable(r2g, 0)
       tile_coord_r(:)%i_indg  = iTable(r2g, 2) 
       tile_coord_r(:)%j_indg  = iTable(r2g, 3)
       
       tile_coord_r(:)%i_indg  =  tile_coord_r(:)%i_indg + i_indg_offset
       tile_coord_r(:)%j_indg  =  tile_coord_r(:)%j_indg + j_indg_offset 

       tile_coord_r(:)%tile_id   = r2g
       tile_coord_r(:)%pfaf_index= iTable(r2g, 4) 
       tile_coord_r(:)%com_lon   = rTable(r2g, 1)
       tile_coord_r(:)%com_lat   = rTable(r2g, 2)

       ! MAPL convention for rTable from MAPL_ReadTilingNC4():
       ! rTable(:,3) = area of tile
       ! rTable(:,4) = area of atm grid cell
    
       do k=1,size(r2g)
          if (rTable(r2g(k),4)/=0.d0) then
             tile_coord_r(k)%frac_cell = rTable(r2g(k),3)/rTable(r2g(k),4)
          else
             tile_coord_r(k)%frac_cell = 0.
          end if
       end do

       ! MAPL_ReadTilingNC4() returns area in [radian2], but tile_coord unit convention is [km2]

       if (ease_grid) then
          tile_coord_r(:)%area = ease_cell_area*tile_coord_r(:)%frac_cell/1000./1000.  ! [km2]
       else
          tile_coord_r(:)%area = rTable(r2g, 3)*MAPL_RADIUS*MAPL_RADIUS/1000./1000.    ! [km2]
       end if

       tile_coord_r(:)%min_lon   = rTable(r2g, 6)
       tile_coord_r(:)%max_lon   = rTable(r2g, 7)
       tile_coord_r(:)%min_lat   = rTable(r2g, 8)
       tile_coord_r(:)%max_lat   = rTable(r2g, 9)
       tile_coord_r(:)%elev      = rTable(r2g, 10)

       tile_coord_r%frac_pfaf    =      nodata_generic
       tile_coord_r%pert_i_indg  = nint(nodata_generic)
       tile_coord_r%pert_j_indg  = nint(nodata_generic)

    else

       allocate(tile_coord(n_tiles))
       allocate(r2g_tmp(n_tiles))
       
       i   = 0
       
       ! WJ notes: i and k are the same---global ids
       !           fid --- num in simulation domain
       N_tiles_land_g = 0 
       do k=1,n_tiles
          
          read(10,'(A)')  tmpline 
          read(tmpline,*) typ
   
          if (typ == MAPL_LAND .or. typ == MAPL_LAND + ExcludeFromDomain) N_tiles_land_g = N_tiles_land_g + 1
   
          ! adding "ExcludeFromDomain" to tile type identifies tiles to be excluded
          !  when non-global domain is created
   
          if (any( tile_types == typ))  then  ! all needed tiles
   
             i=i+1
             tile_coord(i)%tile_id = k
             r2g_tmp(i) = k
                
             ! Not sure ".or. n_grids==1" will always work in the following conditional.
             ! Some Tripolar grid *.til files may have n_grids=1.
             ! - reichle, 2 Aug 2020
             
             if (ease_grid .or. n_grids==1) then  
                
                ! EASE grid til file has fewer columns 
                ! (excludes "tile_id", "frac_pfaf", and "area")
                
                read (tmpline,*)                     &
                     tile_coord(i)%typ,              &   !  1
                     tile_coord(i)%pfaf_index,       &   !  2
                     tile_coord(i)%com_lon,          &   !  3
                     tile_coord(i)%com_lat,          &   !  4
                     tile_coord(i)%i_indg,           &   !  5
                     tile_coord(i)%j_indg,           &   !  6
                     tile_coord(i)%frac_cell             !  7
                
                tile_coord(i)%frac_pfaf = nodata_generic
   
                ! compute area of tile in [km^2]  (units convention in tile_coord structure)
   
                tile_coord(i)%area      = ease_cell_area*tile_coord(i)%frac_cell/1000./1000.  ! [km^2]
                
             else ! not ease grid
                
                if (col_order==1) then
                   
                   ! old "SiB2_V2" file format
   
                   read (tmpline,*)                  &
                        tile_coord(i)%typ,           &   !  1  
                        tile_coord(i)%pfaf_index,    &   !  2  *
                        tile_coord(i)%com_lon,       &   !  3
                        tile_coord(i)%com_lat,       &   !  4
                        tile_coord(i)%i_indg,        &   !  5
                        tile_coord(i)%j_indg,        &   !  6
                        tile_coord(i)%frac_cell,     &   !  7
                        tmpint1,                     &   !  8
                        tmpint2,                     &   !  9  *
                        tmpint3,                     &   ! 10
                        tile_coord(i)%frac_pfaf,     &   ! 11
                        tmpint4,                     &   ! 12  (previously "tile_id")
                        tile_coord(i)%area               ! 13
                   
                else
                   
                   read (tmpline,*)                  &
                        tile_coord(i)%typ,           &   !  1
                        tile_coord(i)%area,          &   !  2  *
                        tile_coord(i)%com_lon,       &   !  3
                        tile_coord(i)%com_lat,       &   !  4
                        tile_coord(i)%i_indg,        &   !  5
                        tile_coord(i)%j_indg,        &   !  6
                        tile_coord(i)%frac_cell,     &   !  7
                        tmpint1,                     &   !  8
                        tile_coord(i)%pfaf_index,    &   !  9  *
                        tmpint2,                     &   ! 10
                        tile_coord(i)%frac_pfaf,     &   ! 11
                        tmpint3                          ! 12  * (previously "tile_id")
                   
                   ! change units of area to [km^2]  - 23 Sep 2010: fixed units, reichle
                   
                   tile_coord(i)%area = tile_coord(i)%area*MAPL_RADIUS*MAPL_RADIUS/1000./1000.
                   
                end if ! col_order 1
                
             end if  ! (ease_grid)
             
             ! fix i_indg and j_indg such that they refer to a global grid
             ! (see above)
             
             tile_coord(i)%i_indg = tile_coord(i)%i_indg + i_indg_offset
             tile_coord(i)%j_indg = tile_coord(i)%j_indg + j_indg_offset
   
          !else ! WY note: keep reading untile the end of the file
   
          !   ! exit if not land
             
          !   if (logit) then
          !      write (logunit,*) 'WARNING: Encountered first non-land tile in *.til file.'
          !      write (logunit,*) '         Stop reading *.til file under the assumption that'
          !      write (logunit,*) '           land tiles are first in *.til file.'
          !      write (logunit,*) '         This is NOT a safe assumption beyond Icarus-NLv[x] tile spaces!!'
          !   end if
          !   
          !   exit ! assuming land comes first in the til file
             
          endif
   
       end do
   
       close(10)
       
       ! i here is the number of tiles including all types specified in 'types'

       n_tiles = i

       ! allocate and fill output variables (r2g, tile_coord_r)

       allocate(r2g,          source = r2g_tmp(   1:n_tiles))
       allocate(tile_coord_r, source = tile_coord(1:n_tiles))
       
       deallocate(tile_coord) 
       deallocate(r2g_tmp)

       ! pert_[x]_indg is not written into the tile_coord file and not needed in preprocessing
       tile_coord_r%pert_i_indg = nint(nodata_generic)
       tile_coord_r%pert_j_indg = nint(nodata_generic)
       tile_coord_r%elev        =      nodata_generic

       call read_catchment_def( catch_def_file, N_tiles_land_g, tile_coord_r )
       
       ! ----------------------------------------------------------------------
       !
       ! if elevation info is still needed, read *gridded* elevation data (check only first tile!)

       ! at this stage, elev should still be needed only for very old bcs that were created before
       ! elev was included in catchment.def (wjiang+reichle, 30 Apr 2025)
       
       ! gridded elevation file is NOT available for EASE grids, where elevation information
       !  is in catchment.def file
       
       if ( tile_coord_r(1)%typ == MAPL_LAND .and. abs(tile_coord_r(1)%elev-nodata_generic)<nodata_tol_generic ) then
          
          i=index(catch_def_file,'/clsm/')
          fname = catch_def_file(1:i)//'topo_DYN_ave_*.data'
          call Execute_command_line('ls '//trim(fname) // ' >topo_DYN_ave.file')
          open(10,file='topo_DYN_ave.file', action='read')
          fname= ''
          read(10,'(A)') fname
          close(10)
          call read_grid_elev( trim(fname), tile_grid_g, n_tiles, tile_coord_r )
   
       end if
       
       if ( tile_coord_r(1)%typ == MAPL_LAND .and. abs(tile_coord_r(1)%elev-nodata_generic)<nodata_tol_generic ) then
          
          if (logit) write (logunit,*) 'WARNING: tile elevation NOT avaialable'
          
       end if
    endif !isNC4
    ! ----------------------------------------------------------------------
    !
    ! fix dateline bug that existed up to and including MERRA version of
    !  *.til and catchment.def files
    
    call fix_dateline_bug_in_tilecoord( n_tiles, tile_grid_g, tile_coord_r ) 

  contains
    
    ! *************************************************************************************
    
    subroutine read_grid_elev( fname, tile_grid, n_tiles, tile_coord )
      
      ! read gridded elevation file (for GEOS-5 discretizations; NOT available
      ! for EASE grids, where elevation information is in catchment.def file)
      
      ! reichle,  8 Dec 2011: bug fix -- bin elev data is stored in single record
      
      character(*),          intent(in)            :: fname
      type(grid_def_type),   intent(in)            :: tile_grid
      integer,               intent(in)            :: n_tiles
      
      type(tile_coord_type), dimension(:), pointer :: tile_coord ! inout
      
      ! local variables
      
      integer :: istat, i, j
      
      real, dimension(tile_grid%N_lon,tile_grid%N_lat) :: grid_elev
      
      ! ---------------------------------------------------------------
      
      if (logit) write (logunit,'(400A)') 'read_grid_elev(): reading from' // trim(fname)
      if (logit) write (logunit,*)
      
      ! open, read, and close file
      
      open(10, file=fname, form='unformatted', status='old', &
           convert='little_endian', action='read', iostat=istat)
      
      if (istat/=0) then
         
         if (logit) write (logunit,*) 'WARNING: cannot open file, returning'
         
         grid_elev = nodata_generic
         
      else
         
         !  binary elevation data is stored in single Fortran record
         
         read (10) (( grid_elev(i,j), i=1,tile_grid%N_lon), j=1,tile_grid%N_lat)
         
         close (10,status='keep')
         
         if (logit) write (logunit,*) 'done reading file'
         if (logit) write (logunit,*)    
         
      end if
      
      ! ---------------------------
      
      ! map elevation to tiles
      
      do i=1,n_tiles
         
         tile_coord(i)%elev = grid_elev( tile_coord(i)%i_indg, tile_coord(i)%j_indg )
         
      end do
      
    end subroutine read_grid_elev
    
    ! *******************************************************************
    
    subroutine fix_dateline_bug_in_tilecoord( n_tiles, tile_grid, tile_coord )
      
      ! bug in com_lon and minlon/maxlon for tiles straddling the dateline
      ! existed through (and including) MERRA tag
      !
      ! for now do not to allow any tiles that straddle the dateline
      !
      ! reichle,  5 Feb 2008
      
      integer,             intent(in) :: n_tiles
 
      type(grid_def_type), intent(in) :: tile_grid
      
      type(tile_coord_type), dimension(:), pointer :: tile_coord ! inout
      
      ! locals
      
      real, parameter :: latlon_tol = 1e-4
      
      integer :: k
      
      real :: this_minlon, this_maxlon
      
      ! --------------------------------------------
      !
      ! check whether there could be tiles crossing the dateline
      
      if ( (tile_grid%ll_lon<-180.) .and.  &
           (.not. (tile_grid%ll_lon-nodata_generic)<nodata_tol_generic) ) then
         
         do k=1,n_tiles
            
            ! min/max longitude of tile definition grid cell
            
            this_minlon = &
                 tile_grid%ll_lon + real(tile_coord(k)%i_indg-1)*tile_grid%dlon
            
            this_maxlon = this_minlon + tile_grid%dlon
            
            ! fix min/max lon
            
            if (abs(tile_coord(k)%max_lon-tile_coord(k)%min_lon)>tile_grid%dlon+latlon_tol) then
               
               if (logit) write (logunit,*) &
                    'resetting min/maxlon in tile_id=', tile_coord(k)%tile_id
               
               ! "push" tile to the east of the dateline
               
               tile_coord(k)%min_lon = -180.
               tile_coord(k)%max_lon = -180. + 0.5*tile_grid%dlon
               
            end if
            
            
            ! check that com_lon is within tile definition grid cell
            
            if ( .not. (  &
                 (tile_coord(k)%com_lon >= this_minlon) .and.                 &
                 (tile_coord(k)%com_lon <= this_maxlon)        ) ) then
               if (logit) write (logunit,*) &
                    'resetting com_lon in tile_id=', tile_coord(k)%tile_id
               
               tile_coord(k)%com_lon = &
                    0.5*(tile_coord(k)%min_lon + tile_coord(k)%max_lon)
               
            end if
            
         end do
      end if
      
    end subroutine fix_dateline_bug_in_tilecoord
    
    ! **********************************************************************
    
    subroutine read_catchment_def( catch_def_file, N_tiles_land_g, tile_coord_r )
      
      ! reichle, 17 May 2011: read elevation data if available
      
      ! format of catchment.def file
      !
      ! Header line: n_tiles
      !
      ! Columns: tile_id, Pfaf, min_lon, max_lon, min_lat, max_lat, [elev]
      !
      ! Elevation [m] is ONLY available for EASE grid tile definitions
      
      character(*), intent(in) :: catch_def_file
      
      integer,      intent(in) :: N_tiles_land_g
      
      type(tile_coord_type), dimension(:), pointer :: tile_coord_r ! inout
      
      ! locals
      
      integer :: i, istat, sweep, N_land_r, N_land_tile
      
      integer :: tmp_tileid, tmp_pfaf
      real :: min_lon, min_lat, max_lon, max_lat, elev
 
      character(len=*), parameter :: Iam = 'read_catchment_def'
      character(len=400)          :: err_msg
      
      ! ---------------------------------------------------------------
      
      ! read file header 
      
      if (logit) write (logunit,'(400A)') &
           'read_catchment_def(): reading from' // trim(catch_def_file)
      if (logit) write (logunit,*)
      
      ! sweep=1: Try reading 7 columns.  If this fails, try again.
      ! sweep=2: Read only 6 columns.
      
      do sweep=1,2
         
         if (logit) write (logunit,*) 'starting sweep ', sweep
         
         open (10, file=trim(catch_def_file), form='formatted', action='read') 
         
         read (10,*) N_land_tile
         
         if ( N_land_tile /= N_tiles_land_g) then
            err_msg = 'tile_coord_file and catch_def_file mismatch. (1)'
            call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
         endif

         if (logit) write (logunit,*) 'file contains coordinates for ', N_land_tile, ' tiles' 
         if (logit) write (logunit,*)
   
         k = 1
         do i=1,N_land_tile
            
            if (sweep==1) then
               
               ! read 7 columns, avoid using exact format specification
               
               read (10,*, iostat=istat) tmp_tileid, tmp_pfaf, &
                    min_lon,    &
                    max_lon,    &
                    min_lat,    &
                    max_lat,    &
                    elev
               
            else
               
               ! read 6 columns, avoid using exact format specification
               
               read (10,*, iostat=istat) tmp_tileid, tmp_pfaf, &
                    min_lon,    &
                    max_lon,    &
                    min_lat,    &
                    max_lat
               
               elev = nodata_generic
               
            end if

            if (tile_coord_r(k)%tile_id == tmp_tileid) then
               tile_coord_r(k)%min_lon = min_lon
               tile_coord_r(k)%max_lon = max_lon
               tile_coord_r(k)%min_lat = min_lat
               tile_coord_r(k)%max_lat = max_lat
               tile_coord_r(k)%elev    = elev
               if (tile_coord_r(k)%pfaf_index   /=tmp_pfaf) then
                  err_msg = 'tile_coord_file and catch_def_file mismatch. (2)'
                  call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
               endif
               k = k + 1
            endif            

            if (istat/=0) then   ! read error
               
               if (sweep==1) then
                  
                  close(10,status='keep')
                  
                  if (logit) write (logunit,*) 'sweep 1 failed, trying sweep 2'
                  
                  exit  ! exit sweep 1, try sweep 2
                  
               else
                  
                  call ldas_abort(LDAS_GENERIC_ERROR, Iam, 'sweep 2 failed')
                  
               end if
               
            end if
            
            if (i == N_land_tile) then  ! reached end of tile loop w/o read error
               
               close(10,status='keep')
               
               if (logit) write (logunit,*) 'sweep ', sweep, 'successfully completed'
               
               return
               
            end if
            
         end do   ! loop through tiles
         
      end do      ! loop through sweeps

      N_land_r = count(tile_coord_r(:)%typ == MAPL_LAND)       
      if ( k-1 /= N_land_r) then
         err_msg = 'tile_coord_r is not completely read'
         call ldas_abort(LDAS_GENERIC_ERROR, Iam, err_msg)
      end if
      
    end subroutine read_catchment_def

    ! -----------------------------------------------------------------
    
  end subroutine LDAS_read_til_file

  ! ************************************************************************************
  
end module preprocess_ldas_routines

! ====================== EOF =======================================================
  
