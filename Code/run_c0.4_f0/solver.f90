      program solver

!     The main body of the CFD solver, calls all subroutines to march towards a
!     flow solution. Extension A: optional time-accurate mode with snapshots.

      use types
      implicit none

      type(t_appvars) :: av
      type(t_bconds) :: bcs
      type(t_match) :: p
      type(t_geometry) :: geom
      type(t_grid) :: g
      real :: d_max = 1, d_avg = 1
      integer :: nstep, nconv = 5, ncheck = 5

!     Extension A variables
      integer :: isnap
      real :: t_next, dt_snap
      logical :: unsteady

      call read_settings(av,bcs)
      unsteady = (av%t_end > 0.0)

      if(av%ni /= -1) then
          call allocate_arrays(av,g,bcs)
          call read_geom(av,geom)
          print *, 'ni, nj =', g%ni, g%nj
          print *, 'size of x =', size(g%x)
          call generate_mesh(geom,g)
      else 
          call read_mesh(av,g,bcs,p)
      end if

      call calc_areas(g)
      call write_output(av,g,1)
      call check_mesh(g)

!     Initial guess: moving-shock initial condition for unsteady runs
      if (unsteady) then
          call shock_guess(av,g,bcs)
      else
          call flow_guess(av,g,bcs,2)
      end if
      call write_output(av,g,2)

      call set_timestep(av,g,bcs)
      av%dt_total = av%dt          ! single uniform timestep for the whole run

      open(unit=3,file='conv_' // av%casename // '.csv')
      open(unit=11,file='stopit')
      write(11,*) 0; close(11);

!     Crocco needs the "previous" cell change to start at zero
      g%dro = 0.0; g%droe = 0.0; g%drovx = 0.0; g%drovy = 0.0

      av%time = 0.0
      isnap = 0
      t_next = 0.0
      dt_snap = 0.0
      if (unsteady) then
          dt_snap = av%t_end / real(max(av%n_snap,1))
          call write_snapshot_mesh(av,g)
          write(6,*) 'Unsteady run: dt =', av%dt_total, ' steps needed =', &
              ceiling(av%t_end / av%dt_total)
          if (ceiling(av%t_end / av%dt_total) > av%nsteps) &
              write(6,*) 'WARNING: nsteps too small to reach t_end'
      end if

      do nstep = 1, av%nsteps

          av%nstep = nstep

!         Snapshot at the first step at or after each target time
          if (unsteady .and. av%time >= t_next .and. isnap <= av%n_snap) then
              call write_snapshot(av,g,isnap)
              isnap = isnap + 1
              t_next = t_next + dt_snap
          end if

          call set_secondary(av,g)
          call apply_bconds(av,g,bcs)
          call euler_iteration(av,g)

          av%time = real(nstep) * av%dt_total

          if(mod(av%nstep,nconv) == 0) then
              call check_conv(av,g,d_avg,d_max)
          end if

          if(mod(av%nstep,ncheck) == 0) then
              call check_stop(av,g)
          end if

!         Unsteady: stop on physical time. Steady: stop on convergence.
          if (unsteady) then
              if (av%time >= av%t_end) exit
          else
              if(d_max < av%d_max .and. d_avg < av%d_avg) then
                  write(6,*) 'Calculation converged in', nstep,'iterations'
                  exit
              end if
          end if

      end do

      write(6,*) 'Calculation completed after', av%nstep,'iterations'
      if (unsteady) call write_snapshot(av,g,isnap)
      call write_output(av,g,3)
      close(3)

      contains

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine shock_guess(av,g,bcs)
!     Two-state initial condition split at x = 0 (moving shock)
      implicit none
      type(t_appvars), intent(in) :: av
      type(t_grid), intent(inout) :: g
      type(t_bconds), intent(inout) :: bcs
      integer :: i, j
      real :: ro_, u_, p_

      do j = 1, g%nj
          do i = 1, g%ni
              if (g%x(i,j) < 0.0) then
                  ro_ = av%ic(1); u_ = av%ic(2); p_ = av%ic(3)
              else
                  ro_ = av%ic(4); u_ = av%ic(5); p_ = av%ic(6)
              end if
              g%ro(i,j)   = ro_
              g%rovx(i,j) = ro_ * u_
              g%rovy(i,j) = 0.0
!             roe = total energy per unit volume
              g%roe(i,j)  = p_/(av%gam - 1.0) + 0.5 * ro_ * u_**2
          end do
      end do

!     flow_guess normally initialises the inlet vectors that apply_bconds
!     relaxes from, so do it here too
      bcs%ro = g%ro(1,:)
      bcs%p  = (av%gam - 1.0) * (g%roe(1,:) - 0.5 * g%rovx(1,:)**2 / g%ro(1,:))

      write(6,*) 'Shock initial guess: left (ro,u,p) =', av%ic(1:3)
      write(6,*) '                    right (ro,u,p) =', av%ic(4:6)

      end subroutine shock_guess

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine write_snapshot_mesh(av,g)
      implicit none
      type(t_appvars), intent(in) :: av
      type(t_grid), intent(in) :: g
      integer :: u
      character(len=256) :: fname

      fname = 'snapmesh_' // av%casename // '.bin'
      open(newunit=u, file=trim(fname), form='unformatted', &
          access='stream', status='replace')
      write(u) int(g%ni,4), int(g%nj,4)
      write(u) real(g%x,8)
      write(u) real(g%y,8)
      close(u)

      end subroutine write_snapshot_mesh

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine write_snapshot(av,g,isnap)
      implicit none
      type(t_appvars), intent(in) :: av
      type(t_grid), intent(in) :: g
      integer, intent(in) :: isnap
      integer :: u
      character(len=256) :: fname

      write(fname,'(a,a,a,i5.5,a)') 'snap_', av%casename, '_', isnap, '.bin'
      open(newunit=u, file=trim(fname), form='unformatted', &
          access='stream', status='replace')
      write(u) real(av%time,8)
      write(u) real(g%ro,4)
      write(u) real(g%roe,4)
      write(u) real(g%rovx,4)
      write(u) real(g%rovy,4)
      close(u)

      end subroutine write_snapshot

      end program solver