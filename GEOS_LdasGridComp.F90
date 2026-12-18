#include "MAPL_Generic.h"

!BOP
! !MODULE: GEOS_LdasGridCompMod - Module to combine children GridComps
module GEOS_LdasGridCompMod

  ! !USES

  use ESMF
  use MAPL

  use GEOS_MetforceGridCompMod,     only: MetforceSetServices     => SetServices
  use GEOS_LandGridCompMod,         only: LandSetServices         => SetServices
  use GEOS_LandPertGridCompMod,     only: LandPertSetServices     => SetServices
  use GEOS_LandAssimGridCompMod,    only: LandAssimSetServices    => SetServices
  use GEOS_LandiceGridCompMod,      only: LandiceSetServices      => SetServices
  use GEOS_RouteGridCompMod,        only: RouteSetServices        => SetServices
  use GEOS_LakeGridCompMod,         only: LakeSetServices         => SetServices

  use GEOS_MetforceAvgGridCompMod,  only: MetforceAvgSetServices  => SetServices
  use GEOS_LandAvgGridCompMod,      only: LandAvgSetServices      => SetServices
  use GEOS_LakeAvgGridCompMod,      only: LakeAvgSetServices      => SetServices
  use GEOS_LandiceAvgGridCompMod,   only: LandiceAvgSetServices   => SetServices
  use GEOS_RouteAvgGridCompMod,     only: RouteAvgSetServices     => SetServices

  use LDAS_TileCoordType,           only: tile_coord_type , T_TILECOORD_STATE, TILECOORD_WRAP
  use LDAS_TileCoordType,           only: grid_def_type, io_grid_def_type, operator (==)
  use LDAS_TileCoordRoutines,       only: get_minExtent_grid, get_ij_ind_from_latlon, io_domain_files
  use LDAS_ConvertMod,              only: esmf2ldas
  use LDAS_PertRoutinesMod,         only: get_pert_grid
  use LDAS_ensdrv_functions,        only: get_io_filename 
  use LDAS_DateTimeMod,             only: date_time_type
  use LDAS_ensdrv_mpi,              only: MPI_tile_coord_type, MPI_grid_def_type
  use LDAS_ensdrv_mpi,              only: init_MPI_types,mpicomm,numprocs,myid 
  use LDAS_ensdrv_mpi,              only: root_proc
  use LDAS_ensdrv_Globals,          only: logunit,logit,root_logit,echo_clsm_ensdrv_glob_param, get_ensid_string

  use catch_constants,              only: echo_catch_constants  
  use StieglitzSnow,                only: StieglitzSnow_echo_constants
  use SurfParams,                   only: SurfParams_init
  use mapl_StateMerge_mod,          only: StateMerge

  implicit none

  private

  ! !PUBLIC MEMBER FUNCTIONS:
  
  public SetServices

  ! !DESCRIPTION: This gridded component (GC) combines the GridComps:
  !     METFORCE, LAND, LANDPERT, METFORCEAVG, LANDAVG, ROUTEAVG, LAKEAVG, LANDICEAVG, and LANDASSIM
  !  into a new composite LDAS GricComp.

  !EOP

  include 'mpif.h'

  ! All children
  integer,allocatable :: LAND(:)
  integer,allocatable :: LAKE(:)
  integer,allocatable :: LANDICE(:)
  integer,allocatable :: ROUTE(:)
  integer,allocatable :: LANDPERT(:)
  integer,allocatable :: METFORCE(:)
  integer             :: LANDASSIM
  integer             :: METFORCEAVG, LANDAVG, ROUTEAVG, LAKEAVG, LANDICEAVG

  ! other global variables
  integer :: NUM_ENSEMBLE       ! number of land,landpert, and route ensemble members (lake & landice have only 1 member for now)
  logical :: land_assim
  logical :: mwRTM
  logical :: ensemble_forcing   ! switch between deterministic and ensemble forcing
  logical :: with_landice       ! true if landice tiles requested by config
  logical :: with_lake          ! true if lake    tiles requested by config
  logical :: with_land          ! true if land    tiles requested by config
  integer :: RUN_ROUTE          ! 0:, no river routing, 1: routing w/o reservoirs, 2: routing w/ reservoirs

contains

  !BOP

  ! !IROTUINE: SetServices -- Set ESMF services for this component

  ! !INTERFACE:

  subroutine SetServices(gc, rc)

    ! !ARGUMENTS:

    type(ESMF_GridComp), intent(inout) :: gc ! gridded component
    integer, optional                  :: rc ! return code

    ! ensemble set up:

    integer :: i, k
    integer :: ens_id
    type(MAPL_MetaComp), pointer :: MAPL=>null()
    ! ErrLog variables
    integer :: status
    character(len=ESMF_MAXSTR) :: Iam
    character(len=ESMF_MAXSTR) :: comp_name
    character(len=ESMF_MAXSTR) :: ensid_string,childname
    character(len=ESMF_MAXSTR) :: LAND_ASSIM_STR, mwRTM_file, ENS_FORCING_STR
    integer                    :: ens_id_width
    integer, allocatable       :: tile_types(:)
    ! Local variables
    type(T_TILECOORD_STATE), pointer :: tcinternal
    type(TILECOORD_WRAP) :: tcwrap

    type(ESMF_Config) :: CF
    integer :: LSM_CHOICE, nra
    integer :: FIRST_ENS_ID
    logical :: isPresent

    ! Begin...

    ! Get my name and setup traceback handle
    Iam = 'SetServices'
    call ESMF_GridCompGet(gc, name=comp_name,CONFIG=CF, rc=status)
    VERIFY_(status)
    Iam = trim(comp_name) // "::" // Iam

    ! Register services for this component
    call MAPL_GridCompSetEntryPoint(                                            &
         gc,                                                                    &
         ESMF_METHOD_INITIALIZE,                                                &
         Initialize,                                                            &
         rc=status                                                              &
         )
    VERIFY_(status)
    call MAPL_GridCompSetEntryPoint(                                            &
         gc,                                                                    &
         ESMF_METHOD_RUN,                                                       &
         Run,                                                                   &
         rc=status                                                              &
         )
    VERIFY_(status)
    call MAPL_GridCompSetEntryPoint(                                            &
         gc,                                                                    &
         ESMF_METHOD_FINALIZE,                                                  &
         Finalize,                                                              &
         rc=status                                                              &
         )
    VERIFY_(status)


    ! Save the tile_coord variable as an internal state of the GridComp
    ! memory for tcwrap%tile_coord is allocated in Initialize()
    allocate(tcinternal, stat=status)
    VERIFY_(status)
    tcwrap%ptr => tcinternal
    call ESMF_UserCompSetInternalState(gc, 'TILE_COORD', tcwrap, status)
    VERIFY_(status)
   
    !create ensemble children
    call MAPL_GetObjectFromGC(gc, MAPL, rc=status)
    VERIFY_(status)
    call MAPL_GetResource ( MAPL, NUM_ENSEMBLE,    Label="NUM_LDAS_ENSEMBLE:", DEFAULT=1,    RC=STATUS)
    VERIFY_(STATUS)
    call MAPL_GetResource ( MAPL, ens_id_width,    Label="ENS_ID_WIDTH:",      DEFAULT=0,    RC=STATUS)
    VERIFY_(STATUS)
    call MAPL_GetResource ( MAPL, RUN_ROUTE,       Label="RUN_ROUTE:",         DEFAULT=0,    RC=STATUS)
    VERIFY_(STATUS)
    call MAPL_GetResource ( MAPL, FIRST_ENS_ID,    Label="FIRST_ENS_ID:",      DEFAULT=0,    RC=STATUS)
    VERIFY_(STATUS)
    call MAPL_GetResource ( MAPL, ENS_FORCING_STR, Label="ENSEMBLE_FORCING:",  DEFAULT="NO", RC=STATUS)
    VERIFY_(STATUS)
    ENS_FORCING_STR =  ESMF_UtilStringUpperCase(ENS_FORCING_STR, rc=STATUS)
    VERIFY_(STATUS)
    ensemble_forcing = (trim(ENS_FORCING_STR) == 'YES')

    call ESMF_ConfigFindLabel( CF, LABEL="TILE_TYPES:", isPresent=isPresent, _RC)
    if (isPresent) then
       nra = ESMF_ConfigGetLen( CF, _RC)
       allocate(tile_types(nra))
       call ESMF_ConfigFindLabel(    CF, LABEL="TILE_TYPES:",             _RC)
       call ESMF_ConfigGetAttribute( CF, valueList=tile_types, count=nra, _RC)
    else
       ! default
       tile_types = [MAPL_LAND] 
    endif

    with_landice = .false.
    with_land    = .false.
    with_lake    = .false.

    if (any(tile_types == MAPL_LANDICE)) with_landice = .true.
    if (any(tile_types == MAPL_LAND   )) with_land    = .true.
    if (any(tile_types == MAPL_LAKE   )) with_lake    = .true.
   
    call MAPL_GetResource ( MAPL, LAND_ASSIM_STR, Label="LAND_ASSIM:", DEFAULT="NO", RC=STATUS)
    VERIFY_(STATUS)
    LAND_ASSIM_STR =  ESMF_UtilStringUpperCase(LAND_ASSIM_STR, rc=STATUS)
    VERIFY_(STATUS)
    land_assim = (trim(LAND_ASSIM_STR) /= 'NO')

    if (land_assim .and. .not. with_land) then
       _ASSERT( .false., "Inconsistent configuration: Land assimilation requested but no land tiles requested.")
    endif

    call MAPL_GetResource ( MAPL, mwRTM_file, Label="LANDASSIM_INTERNAL_RESTART_FILE:", DEFAULT='', RC=STATUS)
    VERIFY_(STATUS)
    mwRTM = ( len_trim(mwRTM_file) /= 0 )
    if (mwRTM .and. .not. with_land) then
       print*, "Warning: Requested mwRTM file is not necessary because no land tiles requested."
       mwRTM = .false.
    endif

    call MAPL_GetResource ( MAPL, LSM_CHOICE, Label="LSM_CHOICE:", DEFAULT=1, RC=STATUS)
    if (LSM_CHOICE /=1 ) then
      _ASSERT( .not. (mwRTM .or. land_assim), "CatchCN is Not Ready for assimilation or mwRTM")
    endif

    if (ensemble_forcing) then
       allocate(METFORCE(NUM_ENSEMBLE))
    else
       allocate(METFORCE(1))
    endif

    if (with_land)    allocate(LAND(   NUM_ENSEMBLE), LANDPERT(NUM_ENSEMBLE))
    if (with_lake)    allocate(LAKE(   1           )                        )     ! for now, only 1 ens member of landice
    if (with_landice) allocate(LANDICE(1           )                        )     ! for now, only 1 ens member of lake 
    if (RUN_ROUTE >= 1) then
       _ASSERT( with_land, "RUNOFF requires exports from land_gridcomp (but not yet from lake or landice, for now).")
       allocate(ROUTE(NUM_ENSEMBLE))
    endif
    ! ens_id_with = 2 + number of digits = total number of chars in ensid_string ("_eXXXX")
    !
    ! Assert ens_id_width<=2+9 so number of digits remains single-digit and "I1" can be
    !   hardwired when assembling a format string.
    ! Assert ens_id_width>=2+3 to avoid user configuration errors when LDAS is coupled into ADAS.
    !   (Met forcing from the atm ensemble uses hardwired, 3-character ensemble IDs.) 

    if (NUM_ENSEMBLE > 1) then
       _ASSERT( ens_id_width < 12, "Must use ens_id_width <= 11  (2 for '_e' + 9 digits max)")
       _ASSERT( ens_id_width >= 5, "Must use ens_id_width >=  5  (2 for '_e' + 3 digits min)")
    endif

    do i=1,NUM_ENSEMBLE
       ens_id = i-1 + FIRST_ENS_ID ! id start form FIRST_ENS_ID
       
       call get_ensid_string(ensid_string, ens_id, ens_id_width, NUM_ENSEMBLE)   ! "_eXXXX"

       ! allow for Catchment ensemble simulation to be forced with single-member met inputs
       if (.not. ensemble_forcing ) ensid_string = ''    

       childname='METFORCE'//trim(ensid_string)
       METFORCE(i) = MAPL_AddChild(gc, name=trim(childname), ss=MetforceSetServices, rc=status)
       VERIFY_(status)
       ! exit after i=1 if using deterministic forcing
       if (.not. ensemble_forcing ) exit
    enddo

    do i=1,NUM_ENSEMBLE
       ens_id = i-1 + FIRST_ENS_ID ! id start form FIRST_ENS_ID

       call get_ensid_string(ensid_string, ens_id, ens_id_width, NUM_ENSEMBLE)

       if (with_land) then
          childname   = 'LANDPERT'//trim(ensid_string)
          LANDPERT(i) = MAPL_AddChild(gc, name=childname, ss=LandPertSetServices, rc=status)
          VERIFY_(status)
          
          childname   = 'LAND'    //trim(ensid_string)
          LAND(i)     = MAPL_AddChild(gc, name=childname, ss=LandSetServices,     rc=status)
          VERIFY_(status)
       endif
       
       if (with_lake    .and. i==1) then                                                      ! for now, only 1 ens member of lake
          childname   = 'LAKE'    //trim(ensid_string)
          LAKE(i)     = MAPL_AddChild(gc, name=childname, ss=LakeSetServices,     rc=status)
          VERIFY_(status)
       endif

       if (with_landice .and. i==1) then                                                      ! for now, only 1 ens member of landice
          childname   = 'LANDICE' //trim(ensid_string)
          LANDICE(i)  = MAPL_AddChild(gc, name=childname, ss=LandiceSetServices,  rc=status)
          VERIFY_(status)
       endif

      if (RUN_ROUTE >= 1) then
         childname    = 'ROUTE'   //trim(ensid_string)
         ROUTE(i)     = MAPL_AddChild(gc, name=childname, ss=RouteSetServices,    rc=status)
         VERIFY_(status)
       endif
    enddo

    if (with_land) then

       if(land_assim .or. mwRTM ) then
          LANDASSIM = MAPL_AddChild(gc, name='LANDASSIM', ss=LandAssimSetServices, rc=status)
          VERIFY_(status)
       endif

       ! Connections
       do i=1,NUM_ENSEMBLE
          k = 1
          if ( ensemble_forcing ) k = i
       ! -LANDPERT-feeds-LAND's-imports-
          call MAPL_AddConnectivity(                                                  &
               gc,                                                                    &
               SRC_NAME = ['TApert         ', 'QApert         ', 'UUpert         ',   &
                           'UWINDLMTILEpert', 'VWINDLMTILEpert', 'PCUpert        ',   &
                           'PLSpert        ', 'SNOpert        ', 'DRPARpert      ',   &
                           'DFPARpert      ', 'DRNIRpert      ', 'DFNIRpert      ',   &
                           'DRUVRpert      ', 'DFUVRpert      ', 'LWDNSRFpert    '],  &
               SRC_ID = LANDPERT(i),                                                  &
               DST_NAME = ['TA         ', 'QA         ', 'UU         ', 'UWINDLMTILE',&
                           'VWINDLMTILE', 'PCU        ', 'PLS        ', 'SNO        ',&
                           'DRPAR      ', 'DFPAR      ', 'DRNIR      ', 'DFNIR      ',&
                           'DRUVR      ', 'DFUVR      ', 'LWDNSRF    '],              &
               DST_ID = LAND(i),                                                      &
               rc = status                                                            &
               )
             VERIFY_(status)

       ! -LAND-feeds-LANDPERT's-imports-
          call MAPL_AddConnectivity(                                                                  &
               gc,                                                                                    &
               SRC_NAME =  ['TC     ','CATDEF ','RZEXC  ','SRFEXC ','WESNN1 ','WESNN2 ','WESNN3 ',    &
                  'GHTCNT1','GHTCNT2','GHTCNT3','GHTCNT4','GHTCNT5','GHTCNT6',                        &
                  'HTSNNN1','HTSNNN2','HTSNNN3','SNDZN1 ','SNDZN2 ','SNDZN3 '],                       &
               SRC_ID = LAND(i),                                                                      &
               DST_NAME =     ['TCPert     ','CATDEFPert ','RZEXCPert  ','SRFEXCPert ','WESNN1Pert ', &
                 'WESNN2Pert ','WESNN3Pert ','GHTCNT1Pert','GHTCNT2Pert',                             &
                 'GHTCNT3Pert','GHTCNT4Pert','GHTCNT5Pert','GHTCNT6Pert',                             &
                 'HTSNNN1Pert','HTSNNN2Pert','HTSNNN3Pert','SNDZN1Pert ',                             &
                 'SNDZN2Pert ','SNDZN3Pert '],                                                        &
               DST_ID = LANDPERT(i),                                                                  &
               rc = status                                                                            &
               )
          VERIFY_(status)

          IF(RUN_ROUTE >= 1) THEN
             call MAPL_AddConnectivity (                              &
                  GC                                                 ,&
                  SHORT_NAME  = (/'RUNOFF  '/)                       ,&   ! RUNOFF = total runoff = surface runoff + baseflow
                  SRC_ID =  LAND(I)                                  ,&
                  DST_ID =  ROUTE(I)                                 ,&
                  RC=STATUS )
             VERIFY_(STATUS)
          ENDIF

       enddo

       if(land_assim .or. mwRTM) then
          ! -LAND-feeds-LANDASSIM's-imports-
          ! Catchment model parameters from first LAND ens member, assumes no parameter perturbations!
          call MAPL_AddConnectivity(                                                                  &
               gc,                                                                                    &
               SHORT_NAME = ['POROS ', 'COND  ','PSIS  ','BEE   ','WPWET ','GNU   ','VGWMAX',         &
                             'BF1   ', 'BF2   ','BF3   ','CDCR1 ','CDCR2 ','ARS1  ',                  &
                             'ARS2  ', 'ARS3  ','ARA1  ','ARA2  ','ARA3  ','ARA4  ',                  &
                             'ARW1  ', 'ARW2  ','ARW3  ','ARW4  ','TSA1  ','TSA2  ','TSB1  ',         &
                             'TSB2  ', 'ATAU  ','BTAU  ','ITY   ','Z2CH  ' ],                         &
               SRC_ID = LAND(1),                                                                      &  ! Note (1) !
               DST_ID = LANDASSIM,                                                                    &
               rc = status                                                                            &
               )
          VERIFY_(status)
       endif
    end if !with_land

    if (with_land) then
       ! METFORCEAVG averages LANDPERT exports, which are on land_locstream
       METFORCEAVG = MAPL_AddChild(gc, name='METFORCEAVG', ss=MetforceAvgSetServices,  rc=status)
       VERIFY_(status)
       LANDAVG    = MAPL_AddChild(gc, name='LANDAVG',     ss=LandAvgSetServices,       rc=status)
       VERIFY_(status)
    endif
    if (with_lake) then
       LAKEAVG    = MAPL_AddChild(gc, name='LAKEAVG',     ss=LakeAvgSetServices,       rc=status)
       VERIFY_(status)
    endif
    if (with_landice) then
       LANDICEAVG = MAPL_AddChild(gc, name='LANDICEAVG',  ss=LandiceAvgSetServices,    rc=status)
       VERIFY_(status)
    endif
    if (RUN_ROUTE>0) then
       ROUTEAVG   = MAPL_AddChild(gc, name='ROUTEAVG',    ss=RouteAvgSetServices,      rc=status)
       VERIFY_(status)
    endif

    call MAPL_TimerAdd(gc, name="Initialize", rc=status)
    VERIFY_(status)
    call MAPL_TimerAdd(gc, name="-LocStreamCreate", rc=status)
    VERIFY_(status)
    call MAPL_TimerAdd(gc, name='Run', rc=status)
    VERIFY_(status)

    ! Terminate all imports
    call MAPL_TerminateImport(gc, ALL=.true., rc=status)
    VERIFY_(status)
    ! Call SetServices for children
    call MAPL_GenericSetServices(gc, rc=status)
    VERIFY_(status)

    ! End
    RETURN_(ESMF_SUCCESS)

  end subroutine SetServices

  subroutine Initialize(gc, import, export, clock, rc)

    type(ESMF_GridComp), intent(inout) :: gc     ! Gridded component
    type(ESMF_State),    intent(inout) :: import ! Import state
    type(ESMF_State),    intent(inout) :: export ! Export state
    type(ESMF_Clock),    intent(inout) :: clock  ! The clock
    integer, optional,   intent(  out) :: rc     ! Error code

    ! !DESCRIPTION:
    ! The Initialize routine creates the grid, locstream for all surface
    ! (surf\_locstream). It then splits this 'Surface' locstream based on mask
    ! (land, lake etc.) and attaches the sub-locstream to the corresponding
    ! child's GridComp.

    !EOP

    ! ErrLog variables
    integer :: status
    character(len=ESMF_MAXSTR) :: Iam
    character(len=ESMF_MAXSTR) :: comp_name
    character(len=ESMF_MAXSTR) :: gridname

    ! ESMF variables
    type(ESMF_Grid) :: agrid ! atospheric grid
    type(ESMF_GridComp), pointer :: gcs(:)=>null() ! Children gridcomps
    character(len=ESMF_MAXSTR), pointer :: gcnames(:)=>null() ! Children's names
    type(ESMF_DELayout) :: layout
    type(ESMF_DistGrid) :: distgrid

    ! MAPL variables
    type(MAPL_LocStream) :: surf_locstream
    type(MAPL_LocStream) :: land_locstream
    type(MAPL_LocStream) :: lake_locstream
    type(MAPL_LocStream) :: landice_locstream
    type(MAPL_LocStream) :: force_locstream
    type(MAPL_MetaComp), pointer :: MAPL=>null() ! GC's MAPL obj
    type(MAPL_MetaComp), pointer :: CHILD_MAPL=>null() ! Child's MAPL obj

    ! LDAS' tile_coord variable
    type(T_TILECOORD_STATE), pointer :: tcinternal
    type(TILECOORD_WRAP) :: tcwrap

    ! Misc variables
    character(len=ESMF_MAXSTR) :: tilingfile
    character(len=300)         :: out_path,decomf
    character(len=ESMF_MAXSTR) :: exp_id
    character(len=ESMF_MAXSTR) :: LDAS_logit
    character(len=ESMF_MAXSTR) :: LAND_PARAMS 
    character(len=ESMF_MAXSTR) :: grid_type 

    integer :: i, j, k, n
    integer :: total_nt, local_nt, tile_id
    integer, pointer :: local_id(:)
    real(ESMF_KIND_R8), pointer     :: centerX(:,:)
    real(ESMF_KIND_R8), pointer     :: centerY(:,:)

    logical :: isEASEv1
    logical :: isEASEv2
    integer :: I1,IN,J1,JN
    real :: lat,lon
    type(ESMF_VM) :: vm
    integer :: mpierr
    logical :: IamRoot

    type(tile_coord_type), dimension(:), pointer :: tile_coord_f => null()

    integer,dimension(:),pointer :: f2g
    integer :: N_f ! number of tiles in full domain
    integer :: LSM_CHOICE

    type(grid_def_type) :: tile_grid_g, pert_grid_g
    type(grid_def_type) :: tile_grid_f, pert_grid_f
    type(grid_def_type) ::              pert_grid_l

    type(date_time_type):: start_time
    type(ESMF_Time)     :: CurrentTime
    !type(CubedSphereGridFactory) :: cubed_sphere_factory
    !type (CubeToLatLonRegridder) :: cube_to_latlon_prototype
    !type (LatLonToCubeRegridder) :: latlon_to_cube_prototype
    !type (CubeToCubeRegridder) :: cube_to_cube_prototype
    real :: DT, DT_Solar
    type(ESMF_Alarm) :: SolarAlarm
    type(ESMF_TimeInterval) :: Solar_DT
    integer, allocatable :: mask(:)

    ! Begin...

    ! Get component's name and setup traceback handle
    call ESMF_GridCompget(gc, name=comp_name, rc=status)
    VERIFY_(status)
    Iam = trim(comp_name) // "::Initialize"
    ! Get MAPL obj
    call MAPL_GetObjectFromGC(gc, MAPL, rc=status)
    VERIFY_(status)

    ! MPI
    call ESMF_VmGetCurrent(vm, rc=status)
    VERIFY_(status)
    IAmRoot = MAPL_Am_I_Root(vm)
    call ESMF_VmGet(vm, mpicommunicator=mpicomm, rc=status)
    VERIFY_(status)
    call MPI_COMM_RANK(mpicomm, myid,mpierr)
    call MPI_COMM_SIZE(mpicomm, numprocs, mpierr )
    root_proc = IAmRoot
    ! Turn timers on
    call MAPL_TimerOn(MAPL, "TOTAL")
    call MAPL_TimerOn(MAPL, "Initialize")

    call ESMF_ClockGet(clock, currTime=CurrentTime, rc=status)
    VERIFY_(status)
    call esmf2ldas(CurrentTime, start_time, rc=status)
    VERIFY_(status)

    call MAPL_GetResource(MAPL,LDAS_logit,'LDAS_logit:',default = "NO",rc = status)
    VERIFY_(status)

    logit = (trim(LDAS_logit) /= 'NO')
    root_logit = (IamRoot .and. logit)

    ! Init catchment constants, currently different in GCM and GEOSldas
    call MAPL_GetResource(MAPL, LAND_PARAMS,Label="LAND_PARAMS:",DEFAULT="Icarus",RC=STATUS)
    VERIFY_(STATUS)
    call MAPL_GetResource ( MAPL, LSM_CHOICE, Label="LSM_CHOICE:", DEFAULT=1, RC=STATUS)
    VERIFY_(STATUS)

    call SurfParams_init(LAND_PARAMS,LSM_CHOICE,RC=STATUS)
    VERIFY_(STATUS)

    call MAPL_GetResource(MAPL, grid_type,Label="GEOSldas.GRID_TYPE:",RC=STATUS)
    VERIFY_(STATUS)

    ! if (trim(grid_type) == "Cubed-Sphere") then
    !    call grid_manager%add_prototype("Cubed-Sphere", cubed_sphere_factory)
    !    associate (method => REGRID_METHOD_BILINEAR, mgr => regridder_manager)
    !       call mgr%add_prototype('Cubed-Sphere', 'LatLon', method, cube_to_latlon_prototype)
    !       call mgr%add_prototype('LatLon', 'Cubed-Sphere', method, latlon_to_cube_prototype)
    !       call mgr%add_prototype('Cubed-Sphere', 'Cubed-Sphere', method, cube_to_cube_prototype)
    !    end associate
    ! endif
    
    ! Create atmospheric (single level atm grid covers all of surface) grid
    call MAPL_GridCreate(gc, rc=status)
    VERIFY_(status)

    ! Get grid info from the gridcomp
    call ESMF_GridCompGet(gc, grid=agrid, rc=status)
    VERIFY_(status)

    ! Get distgrid info from grid
    call ESMF_GridGet(agrid, distgrid=distgrid, rc=status)
    VERIFY_(status)

    ! Get DElayout info from distgrid
    call ESMF_DistGridGet(distgrid, delayout=layout, rc=status)
    VERIFY_(status)

    ! get grid name
    call ESMF_GridGet(agrid, name=gridname, rc=status)
    VERIFY_(STATUS)
    isEASEv1 =.false.
    isEASEv2 =.false.

    if (index(gridname,'EASEv2') /=0) then
       isEASEv2 = .true.
    else if (index(gridname,'EASE') /=0) then
       isEASEv1 = .true.
    endif
    if( isEASEv1) then
       ! To be implemented
    endif
    if( isEASEv2) then
       ! Retrieve the coordinates so we can set them
       call ESMF_GridGetCoord(agrid, coordDim=1, localDE=0, &
            staggerloc=ESMF_STAGGERLOC_CENTER, &
            farrayPtr=centerX, rc=status)
       VERIFY_(STATUS)

       call ESMF_GridGetCoord(agrid, coordDim=2, localDE=0, &
            staggerloc=ESMF_STAGGERLOC_CENTER, &
            farrayPtr=centerY, rc=status)
       VERIFY_(STATUS)

       call ESMF_GRID_INTERIOR(agrid,I1,IN,J1,JN)

       do I = 1,size(centerX,1)
          call MAPL_ease_inverse(gridname,1.0*(I+I1-2),0.0,lat,lon)
          centerX(I,:) = lon * MAPL_DEGREES_TO_RADIANS
       enddo

       do J = 1,size(centerY,2)
          call MAPL_ease_inverse(gridname,0.0,1.0*(J+J1-2),lat,lon)
          centerY(:,J) = lat * MAPL_DEGREES_TO_RADIANS
       enddo

    endif

    ! Get tile file location
    call MAPL_GetResource(                                                      &
         MAPL,                                                                  &
         tilingfile,                                                            &
         'TILING_FILE:',                                                        &
         default = "tile.data",                                                 &
         rc = status                                                            &
         )
    VERIFY_(status)


    !print*," Create LocStream for all surface (land, lake, landice, saltwater)"
    call MAPL_TimerOn(MAPL, "-LocStreamCreate")
    call MAPL_LocStreamCreate(                                                  &
         surf_locstream,                                                        &
         layout = layout,                                                       &
         filename = tilingfile,                                                 &
         name = "Surface",                                                      &
         grid = agrid,                                                          &
         rc = status                                                            &
         )
    VERIFY_(status)

    ! Get children and their im/ex states from MAPL obj
    call MAPL_Get(MAPL, GCS=gcs, GCNAMES=gcnames, rc=status)
    VERIFY_(status)

    ! Create component locstreams as subsets of Surface locstream
    ! and add it to the children's MAPL objects
    ! build the active forcing tile mask in tile-file order: LAND -> LAKE -> LANDICE    
    allocate(mask(0))
    if (with_land) then
       call MAPL_LocStreamCreate(                                               &
          land_locstream,                                                       &
          surf_locstream,                                                       &
          name=gcnames(LAND(1)),                                                &
          mask=[MAPL_LAND],                                                     &
          rc=status                                                             &
          )
       VERIFY_(status)
       mask =[mask,MAPL_LAND]
    endif
    if (with_lake) then
       call MAPL_LocStreamCreate(                                               &
            lake_locstream,                                                     &
            surf_locstream,                                                     &
            name=gcnames(LAKE(1)),                                              &
            mask=[MAPL_LAKE],                                                   &
            rc=status )
       VERIFY_(status)
       mask = [mask, MAPL_LAKE]
    endif
    if (with_landice) then
       call MAPL_LocStreamCreate(                                               &
            landice_locstream,                                                  &
            surf_locstream,                                                     &
            name=gcnames(LANDICE(1)),                                           &
            mask=[MAPL_LANDICE],                                                &
            rc=status                                                           &
            )
       VERIFY_(status)
       mask = [mask, MAPL_LANDICE]
    endif
    
    call MAPL_LocStreamCreate(                                                  &
         force_locstream,                                                       &
         surf_locstream,                                                        &
         name=gcnames(METFORCE(1)),                                             &
         mask=mask,                                                             &
         rc=status                                                              &
         )
    VERIFY_(status)

    call MAPL_TimerOff(MAPL, "-LocStreamCreate")
    ! Convert LAND's LocStream to LDAS' tile_coord and save it in the GridComp
    ! -get-tile-information-from-land's-locstream-
    call MAPL_LocStreamGet(                                                     &
         force_locstream,                                                       &
         NT_LOCAL=local_nt,                                                     &
         LOCAL_ID=local_id,                                                     &
         rc=status                                                              &
         )
    VERIFY_(status)
    
    ! -get-component's-internal-state-
    call ESMF_UserCompGetInternalState(gc, 'TILE_COORD', tcwrap, status)
    VERIFY_(status)
    tcinternal => tcwrap%ptr
    ! -allocate-memory-for-tile-coord-
    allocate(tcinternal%tile_coord(local_nt), stat=status)
    VERIFY_(status)
    allocate(tcinternal%l2f(local_nt))
    VERIFY_(status)

    call MAPL_GetResource ( MAPL, out_path, Label="OUT_PATH:", DEFAULT="./", RC=STATUS)
    call MAPL_GetResource ( MAPL, exp_id, Label="EXP_ID:", DEFAULT="./", RC=STATUS)

    call init_MPI_types()
    
    call MPI_AllReduce(local_nt,total_nt,1,MPI_INT,MPI_SUM,mpicomm,mpierr);

    decomf = get_io_filename(trim(out_path), trim(exp_id), 'ldas_domdecomp', date_time=start_time, &
         dir_name='rc_out', file_ext='.txt')


    if (IamRoot) then
       call io_domain_files('r',trim(out_path), trim(exp_id),N_f,f2g,tile_coord_f,tile_grid_g,tile_grid_f,RC)
       ! WY notes: f2g == tile_coord_f%tile_id
       deallocate(f2g)
       print*, "Number of tiles: ", N_f
       if(N_f /= total_nt) then
          print*, "total_nt = ", total_nt
          stop "tiles number not equal"
       endif
       open(10,file= trim(decomf), action='write')
       write(10,*) N_f
       close(10)
       call io_grid_def_type('w', logunit, tile_grid_f, 'tile_grid_f')

       ! get a grid for perturbations, also used (w/ one exception, see Table) for obs2tile + tiles2obsFOV mapping in EnKF:

       ! ===============================================================================================================
       !  tile_grid            |  pert_grid                          |  obs2tile_grid     |  tiles2obsFOV_grid
       !  (defines tile space) |  (perturbations)                    |  (obs reader)      |  (get_obs_pred)
       ! ===============================================================================================================
       !  lat/lon              |  =tile_grid (i.e., lat/lon)         |  =pert_grid        |  =pert_grid
       ! ---------------------------------------------------------------------------------------------------------------
       !  EASEv[X]             |  =tile_grid (i.e., EASE)            |  =pert_grid        |  =pert_grid
       ! ---------------------------------------------------------------------------------------------------------------
       !  cube-sphere (c3)     |  lat/lon grid of resolution         |  =tile_grid (c3!)  |  =pert_grid (i.e., lat/lon)
       !                       |  similar to that of (c3) tile_grid  |                    | 
       ! ===============================================================================================================

       pert_grid_g = get_pert_grid(tile_grid_g)

       if ( .not. (pert_grid_g==tile_grid_g) ) then

          ! arrive here when tile_grid_g is cube-sphere and pert_grid_g is lat/lon after call to get_pert_grid() above

          !1) get pert_i_indg, pert_j_indg for tiles in (full) domain relative to pert_grid_g
          do i = 1, N_f
             call get_ij_ind_from_latlon( pert_grid_g, tile_coord_f(i)%com_lat, tile_coord_f(i)%com_lon,  &
                  tile_coord_f(i)%pert_i_indg, tile_coord_f(i)%pert_j_indg)
          enddo
          !2) determine pert_grid_f
          pert_grid_f = get_minExtent_grid( N_f, tile_coord_f%pert_i_indg, tile_coord_f%pert_j_indg,      &
               tile_coord_f%min_lon, tile_coord_f%min_lat, tile_coord_f%max_lon, tile_coord_f%max_lat,    &
               pert_grid_g)

       else

          pert_grid_f = tile_grid_f

          ! note that %pert_i_indg and %pert_j_indg were initialized to %i_indg and %j_indg
          !   in io_tile_coord_type() when tile_coord was read via io_domain_files()

       endif
    endif
    
    if (.not. IamRoot) allocate(tile_coord_f(total_nt))
    call MPI_Barrier(mpicomm, mpierr)
    call MPI_BCAST(tile_coord_f, total_nt, MPI_tile_coord_type,0,mpicomm, mpierr)
    call MPI_BCAST(pert_grid_g, 1,         MPI_grid_def_type,  0,mpicomm, mpierr)
    call MPI_BCAST(pert_grid_f, 1,         MPI_grid_def_type,  0,mpicomm, mpierr)
    call MPI_BCAST(tile_grid_g, 1,         MPI_grid_def_type,  0,mpicomm, mpierr)

    block
      i = 1
      j = 0
      do k = 1, local_nt
         do n = i, total_nt
            tile_id = tile_coord_f(n)%tile_id
            if (local_id(k) == tile_id) then
               tcinternal%l2f(k) = n
               i = n + 1
               j = j + 1
               exit
            endif
         enddo
      enddo
      if (j /= local_nt) then
         stop "tile distributtion is wrong. cannot find the right tile"
      endif
      tcinternal%tile_coord = tile_coord_f(tcinternal%l2f)
    end block
    
    ! write the domain decomposition file: gather local tile IDs on root and
    ! write (in order of processes) from root
    block
      integer, allocatable :: nt_vec(:), displs(:), id_all(:)
      character(len=25), allocatable :: lines(:)
      allocate(nt_vec(numprocs), displs(numprocs))
      call MPI_Gather(local_nt, 1, MPI_INTEGER, nt_vec, 1, MPI_INTEGER, 0, mpicomm, mpierr)
      if (IamRoot) then
         displs(1) = 0
         do i = 2, numprocs
            displs(i) = displs(i-1) + nt_vec(i-1)
         enddo
         allocate(id_all(sum(nt_vec)))
      else
         allocate(id_all(0))
      endif
      call MPI_Gatherv(local_id, local_nt, MPI_INTEGER, id_all, nt_vec, displs, MPI_INTEGER, &
           0, mpicomm, mpierr)
      if (IamRoot) then
         ! assemble the lines of each process in memory and write them with a single
         ! (stream) write, which is much faster than one record per tile;
         ! format '(2I12)' plus newline reproduces the list-directed output used previously
         open(10,file= trim(decomf), action='write', position='append', access='stream', &
              form='unformatted', status='old')
         do i = 0, numprocs-1
            if (nt_vec(i+1) == 0) cycle
            allocate(lines(nt_vec(i+1)))
            do j = 1, nt_vec(i+1)
               write(lines(j)(1:24),'(2I12)') id_all(displs(i+1)+j), i
               lines(j)(25:25) = achar(10)
            enddo
            write(10) lines
            deallocate(lines)
         enddo
         close(10)
      endif
      deallocate(nt_vec, displs, id_all)
    end block

    allocate(tcinternal%tile_coord_f,source = tile_coord_f)

    pert_grid_l = get_minExtent_grid(local_nt,                             &
         tcinternal%tile_coord%pert_i_indg, tcinternal%tile_coord%pert_j_indg,   &
         tcinternal%tile_coord%min_lon,     tcinternal%tile_coord%min_lat,       &
         tcinternal%tile_coord%max_lon,     tcinternal%tile_coord%max_lat,       &
         pert_grid_g)

    tcinternal%pgrid_g = pert_grid_g
    tcinternal%pgrid_f = pert_grid_f
    tcinternal%pgrid_l = pert_grid_l
    tcinternal%tgrid_g = tile_grid_g
    
    do i = 1, NUM_ENSEMBLE
       call MAPL_GetObjectFromGC(gcs(METFORCE(i)), CHILD_MAPL, rc=status)
       VERIFY_(status) ! CHILD = METFORCE
       call MAPL_Set(CHILD_MAPL, LocStream=force_locstream, rc=status)
       VERIFY_(status)
       call ESMF_UserCompSetInternalState(gcs(METFORCE(i)), 'TILE_COORD', tcwrap, status)
       VERIFY_(status)

       ! exit after i=1 if using deterministic forcing
       if (.not. ensemble_forcing) exit
    enddo

    do i = 1,NUM_ENSEMBLE

       if (with_land) then 
          call MAPL_GetObjectFromGC(gcs(LAND(i)),     CHILD_MAPL, rc=status)
          VERIFY_(status)
          call MAPL_Set(CHILD_MAPL, LocStream=land_locstream,     rc=status)
          VERIFY_(status)

          call MAPL_GetObjectFromGC(gcs(LANDPERT(i)), CHILD_MAPL, rc=status)
          VERIFY_(status) ! CHILD = LANDPERT
          call MAPL_Set(CHILD_MAPL, LocStream=land_locstream,     rc=status)
          VERIFY_(status)

          ! Add LAND's tile_coord to children's GridComps
          call ESMF_UserCompSetInternalState(gcs(LAND(i)),     'TILE_COORD', tcwrap, status)
          VERIFY_(status)
          call ESMF_UserCompSetInternalState(gcs(LANDPERT(i)), 'TILE_COORD', tcwrap, status)
          VERIFY_(status)
       endif

       if (with_lake    .and. i==1) then                                                      ! for now, only 1 ens member of lake
          call MAPL_GetObjectFromGC(gcs(LAKE(i)),     CHILD_MAPL, rc=status)
          VERIFY_(status)
          call MAPL_Set(CHILD_MAPL, LocStream=lake_locstream,     rc=status)
          VERIFY_(status)
       endif

       if (with_landice .and. i==1) then                                                      ! for now, only 1 ens member of landice
          call MAPL_GetObjectFromGC(gcs(LANDICE(i)),  CHILD_MAPL, rc=status)
          VERIFY_(status)
          call MAPL_Set(CHILD_MAPL, LocStream=landice_locstream,  rc=status)
          VERIFY_(status)
       endif

       if (RUN_ROUTE >= 1) then
          call MAPL_GetObjectFromGC(gcs(ROUTE(i)),    CHILD_MAPL, rc=status)
          VERIFY_(status) 
          call MAPL_Set(CHILD_MAPL, LocStream=land_locstream,     rc=status)
          VERIFY_(status)
       endif

    enddo
    
    if (land_assim .or. mwRTM ) then
       call MAPL_GetObjectFromGC(   gcs(LANDASSIM),   CHILD_MAPL, rc=status)
       VERIFY_(status) 
       call MAPL_Set(   CHILD_MAPL, LocStream=land_locstream,     rc=status)
       VERIFY_(status)

       call ESMF_UserCompSetInternalState(gcs(LANDASSIM), 'TILE_COORD', tcwrap, status)
       VERIFY_(status)
    endif

    if ( with_land) then
       call MAPL_GetObjectFromGC(   gcs(METFORCEAVG), CHILD_MAPL, rc=status)
       VERIFY_(status) 
       ! only land_locstream is averaged.
       call MAPL_Set(   CHILD_MAPL, LocStream=land_locstream,     rc=status)
       VERIFY_(status)

       call MAPL_GetObjectFromGC(   gcs(LANDAVG),     CHILD_MAPL, rc=status)
       VERIFY_(status) ! CHILD = ens_avg
       call MAPL_Set(   CHILD_MAPL, LocStream=land_locstream,     rc=status)
       VERIFY_(status)
    endif
    if ( with_lake) then
       call MAPL_GetObjectFromGC(   gcs(LAKEAVG),     CHILD_MAPL, rc=status)
       VERIFY_(status) ! CHILD = ens_avg
       call MAPL_Set(   CHILD_MAPL, LocStream=lake_locstream,     rc=status)
       VERIFY_(status)
    endif
    if ( with_landice) then
       call MAPL_GetObjectFromGC(   gcs(LANDICEAVG),  CHILD_MAPL, rc=status)
       VERIFY_(status) ! CHILD = ens_avg
       call MAPL_Set(   CHILD_MAPL, LocStream=landice_locstream,  rc=status)
       VERIFY_(status)
    endif

    !if ( RUN_ROUTE >= 1) then
    !   ! not necessary. Route Avg has its own pfaf_locstream
    !   call MAPL_GetObjectFromGC(gcs(ROUTEAVG), CHILD_MAPL, rc=status)
    !endif

    call MAPL_GenericInitialize(gc, import, export, clock, rc=status)
    VERIFY_(status)

    ! solar alarm is created in solar gridcomp. Since GEOSldas doesnot have that gridcomp, it is created here
    ! -create-nonsticky-alarm-
    call MAPL_Get(MAPL, HEARTBEAT = DT, RC=STATUS)
    VERIFY_(STATUS)
    call MAPL_GetResource ( MAPL, DT_Solar, Label="SOLAR_DT:", DEFAULT=DT, RC=STATUS)
    VERIFY_(STATUS)
    call ESMF_TimeIntervalSet(SOLAR_DT, s=NINT(DT_Solar), rc=status)
    VERIFY_(status)
    
    SolarAlarm = ESMF_AlarmCreate(                                         &
         clock,                                                                 &
         name='SOLAR_Alarm',                                                     &
         ringTime=CurrentTime,                                                  &
         ringInterval=SOLAR_DT,                                               &
         sticky=.false.,                                                        &
         rc=status                                                              &
         )
    VERIFY_(status)


    if ( IamRoot) call echo_clsm_ensdrv_glob_param()
    if ( IamRoot) call echo_catch_constants(logunit)
    if ( IamRoot) call StieglitzSnow_echo_constants(logunit)

    ! Turn timer off
    call MAPL_TimerOff(MAPL, "Initialize")
    call MAPL_TimerOff(MAPL, "TOTAL")
    RETURN_(ESMF_SUCCESS)

  end subroutine Initialize

  
  subroutine Run(gc, import, export, clock, rc)

    ! !ARGUMENTS:

    type(ESMF_GridComp), intent(inout) :: gc     ! Gridded component
    type(ESMF_State),    intent(inout) :: import ! Import state
    type(ESMF_State),    intent(inout) :: export ! Export state
    type(ESMF_Clock),    intent(inout) :: clock  ! The clock
    integer, optional,   intent(  out) :: rc     ! Error code

    ! !DESCRIPTION:
    ! Calls children's Run methods.

    !EOP

    ! ErrLog variables
    integer :: status
    character(len=ESMF_MAXSTR) :: Iam
    character(len=ESMF_MAXSTR) :: comp_name

    ! ESMF variables
    type(ESMF_VM) :: vm
    type(ESMF_GridComp), pointer :: gcs(:)
    type(ESMF_State), pointer :: gim(:)
    type(ESMF_State), pointer :: gex(:)
    type(ESMF_State) :: member_export

    character(len=ESMF_MAXSTR), pointer :: gcnames(:)
    type(ESMF_Time) :: ModelTimeCur
    type(date_time_type) :: cur_date_time
    character(len=ESMF_MAXSTR) :: member_name
    character(len=ESMF_MAXSTR) :: ensid_string

    ! MAPL variables
    type(MAPL_MetaComp), pointer :: MAPL

    ! Misc variables
    integer :: igc, i, ens_id, FIRST_ENS_ID, ens_id_width, k
    logical :: IAmRoot
    integer :: LSM_CHOICE
    type (ESMF_Field) :: field
    type (ESMF_State) :: merged_import 

    ! Begin...
    
    ! Get component's name and setup traceback handle
    call ESMF_GridCompget(gc, name=comp_name, rc=status)
    VERIFY_(status)
    Iam = trim(comp_name) // "::Run"

    ! Get MAPL obj
    call MAPL_GetObjectFromGC(gc, MAPL, rc=status)
    VERIFY_(status)

    ! Turn timers on
    call MAPL_TimerOn(MAPL, "TOTAL")
    call MAPL_TimerOn(MAPL, "Run")

    ! Get information about children
    call MAPL_Get(MAPL, GCS=gcs, GIM=gim, GEX=gex, GCNAMES=gcnames, rc=status)
    VERIFY_(STATUS)

    call MAPL_GetResource ( MAPL, ens_id_width, Label="ENS_ID_WIDTH:",      DEFAULT=0,       RC=STATUS)
    VERIFY_(STATUS)
    call MAPL_GetResource ( MAPL, FIRST_ENS_ID, Label="FIRST_ENS_ID:", DEFAULT=0, RC=STATUS)
    VERIFY_(STATUS)

    ! MPI
    call ESMF_VmGetCurrent(vm, rc=status)
    VERIFY_(status)
    IAmRoot = MAPL_Am_I_Root(vm)
    !call ESMF_VmGet(vm, mpicommunicator=mpicomm, rc=status)
    !VERIFY_(status)

    call MAPL_GetResource ( MAPL, LSM_CHOICE, Label="LSM_CHOICE:", DEFAULT=1, RC=STATUS)

    ! Get current time
    call ESMF_ClockGet(clock, currTime=ModelTimeCur, rc=status)
    VERIFY_(status)
    if (IAmRoot) then
       call ESMF_TimePrint(ModelTimeCur, options='string', rc=status)
       VERIFY_(status)
    end if

    ! Write a small, overwritten progress marker ("cap_current") into the scratch/run
    ! directory whenever the simulated time advances, so a job's progress can be checked
    ! without waiting for the restart file or parsing the main log.
    if (IAmRoot) then
       call esmf2ldas(ModelTimeCur, cur_date_time, rc=status)
       VERIFY_(status)

       open(19, file='cap_current', action='write', status='replace', form='formatted')
       write(19,'(i4.4,2i2.2,1x,3i2.2)') cur_date_time%year, cur_date_time%month, cur_date_time%day, &
                            cur_date_time%hour, cur_date_time%min, cur_date_time%sec
       close(19)

    endif

    !phase 2: initialization ( executed once)
    !adjust mean of perturbed forcing or Progn
    if (with_land) then
       do i  = 1,NUM_ENSEMBLE
          igc = LANDPERT(i)
          call MAPL_TimerOn(MAPL, gcnames(igc))
          call ESMF_GridCompRun(gcs(igc), importState=gim(igc), exportState=gex(igc), clock=clock, phase=1, userRC=status)
          VERIFY_(status)
          call MAPL_TimerOff(MAPL, gcnames(igc))
       enddo

       ! Run children GridComps (in order)
       ! Generate raw perturbed force and progn
       do i  = 1,NUM_ENSEMBLE
          igc = LANDPERT(i)
          call MAPL_TimerOn(MAPL, gcnames(igc))
          call ESMF_GridCompRun(gcs(igc), importState=gim(igc), exportState=gex(igc), clock=clock, phase=2, userRC=status)
          VERIFY_(status)
          call MAPL_TimerOff(MAPL, gcnames(igc))
       enddo
    endif ! with_land

    do i = 1, NUM_ENSEMBLE
       igc = METFORCE(i)
       call MAPL_TimerOn(   MAPL, gcnames(igc))
       call ESMF_GridCompRun(   gcs(igc), importState=gim(igc), exportState=gex(igc), clock=clock, phase=1, userRC=status)
       VERIFY_(status)
       call MAPL_TimerOff(   MAPL, gcnames(igc))
       ! exit after i=1 if using deterministic forcing
       if (.not. ensemble_forcing) exit
    enddo

    ! distribute surface met forcing (export forcing to imports of land, landpert, and landice)
    do i = 1,NUM_ENSEMBLE
       k = 1
       if (ensemble_forcing) k = i
       igc = METFORCE(k)
       call MAPL_TimerOn(MAPL, gcnames(igc))

       if (with_land) then
          call ESMF_GridCompRun(gcs(igc), importState=gex(igc), exportState=gim(LAND(i)),     clock=clock, phase=2, userRC=status)
          VERIFY_(status)
          call ESMF_GridCompRun(gcs(igc), importState=gex(igc), exportState=gim(LANDPERT(i)), clock=clock, phase=3, userRC=status)
          VERIFY_(status)
       endif

       if (with_landice .and. i==1) then                                                      ! for now, only 1 ens member of lake
          call ESMF_GridCompRun(gcs(igc), importState=gex(igc), exportState=gim(LANDICE(i)),  clock=clock, phase=4, userRC=status)
          VERIFY_(status)
       endif
       if (with_lake    .and. i==1) then                                                      ! for now, only 1 ens member of landice
          call ESMF_GridCompRun(gcs(igc), importState=gex(igc), exportState=gim(LAKE(i)),     clock=clock, phase=5, userRC=status)
          VERIFY_(status)
       endif
       call MAPL_TimerOff(MAPL, gcnames(igc))
    enddo
    
    do i  = 1,NUM_ENSEMBLE

       if (with_land) then
          !ApplyForcePert
          igc = LANDPERT(i)
          call MAPL_TimerOn(MAPL, gcnames(igc))
          call ESMF_GridCompRun(gcs(igc), importState=gim(igc), exportState=gex(igc), clock=clock, phase=3, userRC=status)
          VERIFY_(status)
          call MAPL_TimerOff(MAPL, gcnames(igc))

          ! Use landpert's output as the input to calculate the ensemble average forcing
          ! W.J note: So far it is only for the Catchment model. 
          ! To make CatchmentCN work with assim, the export from landgrid and catchmentCN grid need to be modified.  
          if ( LSM_CHOICE == 1 ) then 
             !WJ note: The export only has land_locstream
             call ESMF_GridCompRun(gcs(METFORCEAVG), importState=gex(igc), exportState=gex(METFORCEAVG), clock=clock, userRC=status)
             VERIFY_(status)
          endif

          ! Run the land model
          igc = LAND(i)
          call MAPL_TimerOn(MAPL, gcnames(igc))
          call ESMF_GridCompRun(gcs(igc),        importState=gim(igc), exportState=gex(igc),        clock=clock, phase=1, userRC=status)
          VERIFY_(status)
          call ESMF_GridCompRun(gcs(igc),        importState=gim(igc), exportState=gex(igc),        clock=clock, phase=2, userRC=status)
          VERIFY_(status)
          call MAPL_TimerOff(MAPL, gcnames(igc))
       endif ! with_land

       if (with_landice .and. i==1) then                                                      ! for now, only 1 ens member of landice
          igc = LANDICE(i)
          call MAPL_TimerOn(MAPL, gcnames(igc))
          call ESMF_GridCompRun(gcs(igc),        importState=gim(igc), exportState=gex(igc),        clock=clock, phase=1, userRC=status)
          VERIFY_(status)
          call ESMF_GridCompRun(gcs(igc),        importState=gim(igc), exportState=gex(igc),        clock=clock, phase=2, userRC=status)
          VERIFY_(status)
          call ESMF_GridCompRun(gcs(LANDICEAVG), importState=gex(igc), exportState=gex(LANDICEAVG), clock=clock,          userRC=status)
          VERIFY_(status)
          call MAPL_TimerOff(MAPL, gcnames(igc))
       endif ! with_land_ice

       if (with_lake    .and. i==1) then                                                      ! for now, only 1 ens member of lake
          igc = LAKE(i)
          call MAPL_TimerOn(MAPL, gcnames(igc))
          call ESMF_GridCompRun(gcs(igc),        importState=gim(igc), exportState=gex(igc),        clock=clock, phase=1, userRC=status)
          VERIFY_(status)
          call ESMF_GridCompRun(gcs(igc),        importState=gim(igc), exportState=gex(igc),        clock=clock, phase=2, userRC=status)
          VERIFY_(status)
          call ESMF_GridCompRun(gcs(LAKEAVG),    importState=gex(igc), exportState=gex(LAKEAVG),    clock=clock,          userRC=status)
          VERIFY_(status)
          call MAPL_TimerOff(MAPL, gcnames(igc))
       endif ! with_lake

       if ( RUN_ROUTE >= 1 ) then
          igc = ROUTE(i)
          call MAPL_TimerOn(MAPL, gcnames(igc))
          call ESMF_GridCompRun(gcs(igc),        importState=gim(igc), exportState=gex(igc),        clock=clock, phase=1, userRC=status)
          VERIFY_(status)
          call ESMF_GridCompRun(gcs(ROUTEAVG),   importState=gex(igc), exportState=gex(ROUTEAVG),   clock=clock,          userRC=status)
          VERIFY_(status)
          call MAPL_TimerOff(MAPL, gcnames(igc))
       endif ! river-routine

       if (with_land) then
          ! ApplyPrognPert - moved: now before calculating ensemble average that is picked up by land analysis and HISTORY; reichle 28 May 2020 
          igc = LANDPERT(i)
          call MAPL_TimerOn(MAPL, gcnames(igc))
          call ESMF_GridCompRun(gcs(igc), importState=gim(igc), exportState=gex(igc), clock=clock, phase=4, userRC=status)
          VERIFY_(status)
          call MAPL_TimerOff(MAPL, gcnames(igc))

          ! Use LAND's output as the input to calculate the ensemble average
          igc = LAND(i)
          if (LSM_CHOICE == 1) then
             ! collect cat_param
             ens_id = i-1 + FIRST_ENS_ID ! id start form FIRST_ENS_ID
             call get_ensid_string(ensid_string, ens_id, ens_id_width, NUM_ENSEMBLE)  

             member_name = 'CATCH'//trim(ensid_string)//"_Exports"

             call ESMF_StateGet(gex(igc), trim(member_name), member_export, _RC)
             call ESMF_StateGet(gex(igc), "Z2CH", field, _RC)
             call ESMF_StateAddReplace(member_export, [field],_RC)
             call ESMF_StateGet(gex(igc), "LAI", field, _RC)
             call ESMF_StateAddReplace(member_export, [field],_RC)

             call ESMF_GridCompRun(gcs(LANDAVG), importState=member_export, exportState=gex(LANDAVG), clock=clock,phase=2, userRC=status)
             VERIFY_(status)
             call ESMF_GridCompRun(gcs(LANDAVG), importState=member_export, exportState=gex(LANDAVG), clock=clock,phase=1, userRC=status)
             VERIFY_(status)

             if( mwRTM ) then
                ! Calculate ensemble-average L-band Tb using LAND's output (add up and normalize after last member has been added)
                call ESMF_GridCompRun(gcs(LANDASSIM), importState=member_export, exportState=gex(LANDASSIM), clock=clock,phase=3, userRC=status)
                VERIFY_(status)
             endif
          endif
       endif ! with_land
    enddo
    
    if ( mwRTM .and. LSM_CHOICE == 1 ) then
       ! output_smapl4smlmc
       call ESMF_GridCompRun(gcs(LANDASSIM), importState=gim(LANDASSIM), exportState=gex(LANDASSIM), clock=clock,phase=4, userRC=status)
       VERIFY_(status)
    endif

    ! Run land analysis
    if (land_assim) then 
       igc = LANDASSIM
       call MAPL_TimerOn(MAPL, gcnames(igc))
       ! Get EnKF increments and apply to "cat_progn" (imported from LANDAVG via "use" statement!); otherwise import state is export
       ! from LANDAVG
       merged_Import = StateMerge(gex(LANDAVG), gex(METFORCEAVG), _RC)
       call ESMF_GridCompRun(gcs(igc), importState=merged_Import, exportState=gex(igc), clock=clock, phase=1, userRC=status)
       VERIFY_(status)
       call ESMF_StateDestroy(merged_Import, noGarbage=.true., _RC)

       do i = 1,NUM_ENSEMBLE
          ! Extract updated exports from "cat_progn" 
          call ESMF_GridCompRun(gcs(igc), importState=gim(igc), exportState=gex(LAND(i)), clock=clock, phase=2, userRC=status)
          VERIFY_(status)

       enddo
       call MAPL_TimerOff(MAPL, gcnames(igc))
    endif

    ! Turn timers off
    call MAPL_TimerOff(MAPL, "Run")
    call MAPL_TimerOff(MAPL, "TOTAL")

    ! End
    RETURN_(ESMF_SUCCESS)

  end subroutine Run


  !BOP

  ! !IROTUINE: Finalize -- finalize method for LDAS GC

  ! !INTERFACE:
  
  subroutine Finalize(gc, import, export, clock, rc)

    ! !ARGUMENTS:

    type(ESMF_GridComp), intent(inout) :: gc     ! Gridded component
    type(ESMF_State),    intent(inout) :: import ! Import state
    type(ESMF_State),    intent(inout) :: export ! Export state
    type(ESMF_Clock),    intent(inout) :: clock  ! The clock
    integer, optional,   intent(  out) :: rc     ! Error code

    ! !DESCRIPTION:
    ! Clean-up.

    !EOP

    ! ErrLog variables
    integer :: status
    character(len=ESMF_MAXSTR) :: Iam
    character(len=ESMF_MAXSTR) :: comp_name

    ! Internal state variables
    type(T_TILECOORD_STATE), pointer :: tcinternal
    type(TILECOORD_WRAP) :: tcwrap

    ! Begin...

    ! Get component's name and setup traceback handle
    call ESMF_GridCompget(gc, name=comp_name, rc=status)
    VERIFY_(status)
    Iam = trim(comp_name) // "::Finalize"

    ! Get component's internal state
    call ESMF_UserCompGetInternalState(gc, 'TILE_COORD', tcwrap, status)
    VERIFY_(status)
    tcinternal => tcwrap%ptr

    ! ! Clean up internal state's tile_coord variable
    ! if (associated(tcinternal%tile_coord)) deallocate(tcinternal%tile_coord)

    ! Call Finalize for every child
    call MAPL_GenericFinalize(gc, import, export, clock, rc=status)
    VERIFY_(status)

    ! End
    RETURN_(ESMF_SUCCESS)

  end subroutine Finalize

end module GEOS_LdasGridCompMod
