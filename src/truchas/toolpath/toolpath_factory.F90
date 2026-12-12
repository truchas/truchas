!!
!! TOOLPATH_FACTORY
!!
!! This module provides a procedure for instantiating a new TOOLPATH object.
!!
!! Neil N. Carlson <nnc@lanl.gov>
!! November 2016; revised December 2026 to use new fYAJL parser.
!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!
!! This file is part of Truchas. 3-Clause BSD license; see the LICENSE file.
!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!
!! PROGRAMMING INTERFACE
!!
!!  A TOOLPATH object is intended to describe the motion through space of some
!!  object or part; for example, a laser or piece of the problem domain. It is
!!  basically just a path function giving position coordinates as a function of
!!  time.  The path is described as a sequence of path segments.
!!
!!  CALL ALLOC_TOOLPATH(THIS, PARAMS, STAT, ERRMSG) allocates and initializes
!!    the TYPE(TOOLPATH) argument THIS. The parameter list PARAMS provides the
!!    data used to initialize the object. The following parameters are recognized.
!!
!!      'start-time' -- starting time of the path (default 0)
!!      'start-coord' -- starting position of the path (default (0,0,0))
!!      'time-scale-factor' -- multiplicative time scale factor (default 1)
!!      'coord-scale-factor' -- multiplicative space scale factor (default 1)
!!      'command-string' -- string containing the list of path commands
!!      'command-file' -- file from which to read the list of path commands
!!
!!    Either 'command-string' or 'command-file' are required.  The path
!!    commands are JSON-format text of the following form:
!!
!!      [<command>, <command>, ...]
!!
!!    where <command> is one of the following:
!!
!!      ["dwell", DT]
!!
!!          Remain at the current position for the time interval DT.
!!
!!      ["moverel", [DX,DY,DZ], S, A, D]
!!
!!          Linear displacement from the current position.  Motion accelerates
!!          from rest to a constant speed, and then decelerates to rest at the
!!          position (DX,DY,DZ) relative to the current position.  The linear
!!          speed, acceleration, and deceleration are S, A, and D, respectively.
!!          If D is omitted, its value is taken to be A.  If both A and D are
!!          omitted then instantaneous acceleration/deceleration to speed S is
!!          assumed.
!!
!!      ["setflag", N1, N2, ...]
!!      ["clrflag", N1, N2, ...]
!!
!!          Sets or clears the indicated flags.  32 flags (0 through 31) are
!!          available.  The setting (set or clear) of a flag holds for all
!!          subsequent motions (above) until changed.  All flags start clear.
!!
!!    Except for the integer flag numbers, real numeric values may be integer
!!    or floating point numbers; i.e., 1 is an acceptable alternative to 1.0
!!

module toolpath_factory

  use toolpath_type
  use parameter_list_type
  use fyajl_parser_type
  use,intrinsic :: iso_fortran_env, only: r8 => real64, int64
  implicit none
  private

  public :: alloc_toolpath, toolpath

  type, extends(fyajl_callbacks) :: path_builder
    type(toolpath), allocatable :: path
    integer :: state, flags
    real(r8) :: tsf, csf
    real(r8) :: t, r(3)
    real(r8) :: dt, dr(3), speed, accel, decel
  contains
    procedure :: init
    !! Deferred callback functions from the abstract base type
    procedure :: start_object
    procedure :: end_object
    procedure :: member_name
    procedure :: null_value
    procedure :: logical_value
    procedure :: integer_value
    procedure :: real_value
    procedure :: string_value
    procedure :: start_array
    procedure :: end_array
  end type path_builder

  !! Parser state flags
  enum, bind(c)
    enumerator :: STATE_INIT=0, STATE_DONE, STATE_COMMAND, STATE_ACTION, &
        STATE_SETFLAG1, STATE_SETFLAG2, STATE_CLRFLAG1, STATE_CLRFLAG2,  &
        STATE_DR, STATE_DX, STATE_DY, STATE_DZ, STATE_DR_DONE, &
        STATE_SPEED, STATE_ACCEL, STATE_DECEL, STATE_MOVEREL_DONE, &
        STATE_DWELL_DT, STATE_DWELL_DONE
  end enum

contains

  subroutine alloc_toolpath(path, params, stat, errmsg)

    use string_utilities, only: i_to_c

    type(toolpath), allocatable, intent(out) :: path
    type(parameter_list) :: params
    integer, intent(out) :: stat
    character(:), allocatable, intent(out) :: errmsg

    type(path_builder), target :: builder
    type(fyajl_parser), target :: parser
    character(:), allocatable, target :: string
    integer :: lun, ios, fyajl_stat

    stat = 0

    call builder%init(params)

    if (params%is_parameter('command-string')) then ! parse string
      call parser%init(builder)
      call params%get('command-string', string)
      call parser%parse_string(string, fyajl_stat)
      if (fyajl_stat /= FYAJL_STATUS_OK) then
        errmsg = parser%get_error()
        stat = 1
        return
      end if

    else  ! parse file
      call params%get('command-file', string)
      open(newunit=lun,file=string,action='read',access='stream',form='unformatted',iostat=ios)
      if (ios /= 0) then
        errmsg = 'unable to open file "' // string // '": iostat=' // i_to_c(ios)
        stat = -1
        return
      end if
      call parser%init(builder, FYAJL_ALLOW_COMMENTS, fyajl_stat)
      if (fyajl_stat /= FYAJL_STATUS_OK) then
        errmsg = parser%get_error()
        stat = -1
        return
      end if
      call parser%parse_unit(lun, fyajl_stat)
      close(lun)
      if (fyajl_stat /= FYAJL_STATUS_OK) then
        errmsg = parser%get_error()
        stat = 1
        return
      end if
    end if

    call move_alloc(builder%path, path)

  end subroutine alloc_toolpath

  !! Initialize the PATH_BUILDER object
  subroutine init(this, params)

    class(path_builder), intent(out) :: this
    type(parameter_list) :: params

    real(r8), allocatable :: r(:)

    call params%get('start-time',  this%t, default=0.0_r8)
    call params%get('start-coord', r, default=[0.0_r8, 0.0_r8, 0.0_r8])
    call params%get('time-scale-factor',  this%tsf, default=1.0_r8)
    call params%get('coord-scale-factor', this%csf, default=1.0_r8)

    this%t = this%tsf * this%t
    this%r = this%csf * r
    this%flags = 0  ! all start cleared

    allocate(this%path)
    call this%path%append_path_segment(new_start_segment(this%t, this%r, this%flags))

    this%state = STATE_INIT

  end subroutine init

!!!! FYAJL PARSER CALLBACK FUNCTIONS !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  subroutine start_array(this, message)
    class(path_builder), intent(inout) :: this
    character(:), allocatable, intent(out) :: message
    select case (this%state)
    case (STATE_INIT)
      this%state = STATE_COMMAND
    case (STATE_COMMAND)
      this%state = STATE_ACTION
    case (STATE_DR)
      this%state = STATE_DX
    case default
      message = 'array not expected here'
    end select
  end subroutine start_array

  subroutine end_array(this, message)
    use xyz_motion_class
    use dwell_xyz_motion_type
    use linear_xyz_motion_type
    class(path_builder), intent(inout) :: this
    character(:), allocatable, intent(out) :: message
    class(xyz_motion), allocatable :: move
    select case (this%state)
    case (STATE_COMMAND)
      call this%path%append_path_segment(new_final_segment(this%t, this%r, this%flags))
      this%state = STATE_DONE
    case (STATE_SETFLAG2, STATE_CLRFLAG2)
      this%state = STATE_COMMAND
    case (STATE_DWELL_DONE)
#ifdef NO_2008_LHS_POLY_REALLOC
      allocate(move, source=dwell_xyz_motion(this%r, t0=this%t, dt=this%dt))
#else
      move = dwell_xyz_motion(this%r, t0=this%t, dt=this%dt)
#endif
      this%t = move%final_time(); this%r = move%final_coord()
      call this%path%append_path_segment(new_path_segment(move, this%flags))
      this%state = STATE_COMMAND
    case (STATE_DR_DONE)
      this%state = STATE_SPEED
    case (STATE_ACCEL)
#ifdef NO_2008_LHS_POLY_REALLOC
      allocate(move, source=linear_xyz_motion(this%t, this%r, this%dr, this%speed))
#else
      move = linear_xyz_motion(this%t, this%r, this%dr, this%speed)
#endif
      this%t = move%final_time(); this%r = move%final_coord()
      call this%path%append_path_segment(new_path_segment(move, this%flags))
      this%state = STATE_COMMAND
    case (STATE_DECEL)
#ifdef NO_2008_LHS_POLY_REALLOC
      allocate(move, source=linear_xyz_motion(this%t, this%r, this%dr, this%speed, this%accel))
#else
      move = linear_xyz_motion(this%t, this%r, this%dr, this%speed, this%accel)
#endif
      this%t = move%final_time(); this%r = move%final_coord()
      call this%path%append_path_segment(new_path_segment(move, this%flags))
      this%state = STATE_COMMAND
    case (STATE_MOVEREL_DONE)
#ifdef NO_2008_LHS_POLY_REALLOC
      allocate(move, source=linear_xyz_motion(this%t, this%r, this%dr, this%speed, this%accel, this%decel))
#else
      move = linear_xyz_motion(this%t, this%r, this%dr, this%speed, this%accel, this%decel)
#endif
      this%t = move%final_time(); this%r = move%final_coord()
      call this%path%append_path_segment(new_path_segment(move, this%flags))
      this%state = STATE_COMMAND
    case default
      message = 'premature end to array'
    end select
  end subroutine end_array

  subroutine integer_value(this, value, message)
    class(path_builder), intent(inout) :: this
    integer(int64), intent(in) :: value
    character(:), allocatable, intent(out) :: message
    select case (this%state)
    case (STATE_SETFLAG1,STATE_SETFLAG2)
      if (value >= 0 .and. value < bit_size(this%flags)) then
        this%flags = ibset(this%flags,pos=value)
        this%state = STATE_SETFLAG2
      else
        message = 'invalid flag number'
      end if
    case (STATE_CLRFLAG1,STATE_CLRFLAG2)
      if (value >= 0 .and. value < bit_size(this%flags)) then
        this%flags = ibclr(this%flags,pos=value)
        this%state = STATE_CLRFLAG2
      else
        message = 'invalid flag number'
      end if
    case (STATE_DWELL_DT)
      if (value > 0) then
        this%dt = this%tsf * value
        this%state = STATE_DWELL_DONE
      else
        message = 'positive value expected'
      end if
    case (STATE_DX)
      this%dr(1) = this%csf * value
      this%state = STATE_DY
    case (STATE_DY)
      this%dr(2) = this%csf * value
      this%state = STATE_DZ
    case (STATE_DZ)
      this%dr(3) = this%csf * value
      this%state = STATE_DR_DONE
    case (STATE_SPEED)
      if (value > 0) then
        this%speed = (this%csf/this%tsf) * value
        this%state = STATE_ACCEL
      else
        message = 'positive value expected'
      end if
    case (STATE_ACCEL)
      if (value > 0) then
        this%accel = (this%csf/this%tsf**2) * value
        this%state = STATE_DECEL
      else
        message = 'positive value expected'
      end if
    case (STATE_DECEL)
      if (value > 0) then
        this%decel = (this%csf/this%tsf**2) * value
        this%state = STATE_MOVEREL_DONE
      else
        message = 'positive value expected'
      end if
    case default
      message = 'number not expected here'
    end select
  end subroutine integer_value

  subroutine real_value(this, value, message)
    class(path_builder), intent(inout) :: this
    real(r8), intent(in) :: value
    character(:), allocatable, intent(out) :: message
    select case (this%state)
    case (STATE_DWELL_DT)
      if (value > 0) then
        this%dt = this%tsf * value
        this%state = STATE_DWELL_DONE
      else
        message = 'positive value expected'
      end if
    case (STATE_DX)
      this%dr(1) = this%csf * value
      this%state = STATE_DY
    case (STATE_DY)
      this%dr(2) = this%csf * value
      this%state = STATE_DZ
    case (STATE_DZ)
      this%dr(3) = this%csf * value
      this%state = STATE_DR_DONE
    case (STATE_SPEED)
      if (value > 0) then
        this%speed = (this%csf/this%tsf) * value
        this%state = STATE_ACCEL
      else
        message = 'positive value expected'
      end if
    case (STATE_ACCEL)
      if (value > 0) then
        this%accel = (this%csf/this%tsf**2) * value
        this%state = STATE_DECEL
      else
        message = 'positive value expected'
      end if
    case (STATE_DECEL)
      if (value > 0) then
        this%decel = (this%csf/this%tsf**2) * value
        this%state = STATE_MOVEREL_DONE
      else
        message = 'positive value expected'
      end if
    case default
      message = 'floating number not expected here'
    end select
  end subroutine real_value

  subroutine string_value(this, value, message)
    class(path_builder), intent(inout) :: this
    character(*), intent(in) :: value
    character(:), allocatable, intent(out) :: message
    select case (this%state)
    case (STATE_ACTION)
      select case (value)
      case ('setflag')
        this%state = STATE_SETFLAG1
      case ('clrflag')
        this%state = STATE_CLRFLAG1
      case ('dwell')
        this%state = STATE_DWELL_DT
      case ('moverel')
        this%state = STATE_DR
      case default
        message = 'invalid action "' // value // '"'
      end select
    case default
      message = 'string not expected here'
    end select
  end subroutine string_value

  !! The remaining parsing events are not part of the restricted path language.

  subroutine start_object(this, message)
    class(path_builder), intent(inout) :: this
    character(:), allocatable, intent(out) :: message
    message = 'invalid toolpath syntax'
  end subroutine start_object

  subroutine end_object(this, message)
    class(path_builder), intent(inout) :: this
    character(:), allocatable, intent(out) :: message
    message = 'invalid toolpath syntax'
  end subroutine end_object

  subroutine member_name(this, value, message)
    class(path_builder), intent(inout) :: this
    character(:), allocatable, intent(out) :: message
    character(*), intent(in) :: value
    message = 'invalid toolpath syntax'
  end subroutine member_name

  subroutine null_value(this, message)
    class(path_builder), intent(inout) :: this
    character(:), allocatable, intent(out) :: message
    message = 'invalid toolpath syntax'
  end subroutine null_value

  subroutine logical_value(this, value, message)
    class(path_builder), intent(inout) :: this
    character(:), allocatable, intent(out) :: message
    logical, intent(in) :: value
    message = 'invalid toolpath syntax'
  end subroutine logical_value

end module toolpath_factory
