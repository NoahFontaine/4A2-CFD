
      program solver

!     The main body of the CFD solver, calls all subroutines to march towards a
!     flow solution

!     Change to the directory you want to run your case within and execute with
!     "path_to_solver/solver.x < input_casename.txt" to run with screen output
!     or "path_to_solver/solver.x < input_casename.txt > log_casename.txt &" to
!     run in the background

!     Use derived data types defined in a separate module
      use types

!     Don't use historical implicit variable naming
      implicit none

!     Explicitly declare the required variables
      type(t_appvars) :: av
      type(t_bconds) :: bcs
      type(t_match) :: p
      type(t_geometry) :: geom
      type(t_grid), target :: g, g2, g3
      type(t_grid), pointer :: current_grid
      real :: d_max = 1, d_avg = 1
      integer :: nstep, nrkut, ilevel, nconv = 5, ncheck = 5, nrkuts = 4
      character(len=6) :: level_name

!     Read in the data on the run settings
      call read_settings(av,bcs)

!     Determine whether to generate the mesh within this Fortran program or read
!     it directly from a binary file written in Python
      if(av%ni /= -1) then

!         Now the size of the grid is known, the space in memory can be 
!         allocated within the grid type
          call allocate_arrays(av,g,bcs)

!         Read in the case geometry
          call read_geom(av,geom)

!         Set up the mesh coordinates, interpolated between the geometry curves
          call generate_mesh(geom,g)

!         Create the two coarser mesh levels by retaining every second node
          call allocate_grid(g2,(g%ni+1)/2,(g%nj+1)/2)
          call allocate_grid(g3,(g2%ni+1)/2,(g2%nj+1)/2)
          g2%x = g%x(1:g%ni:2,1:g%nj:2)
          g2%y = g%y(1:g%ni:2,1:g%nj:2)
          g2%wall = g%wall(1:g%ni:2,1:g%nj:2)
          g3%x = g2%x(1:g2%ni:2,1:g2%nj:2)
          g3%y = g2%y(1:g2%ni:2,1:g2%nj:2)
          g3%wall = g2%wall(1:g2%ni:2,1:g2%nj:2)

      else 

!         Read the mesh coordinates directly from file - used for extension
          call read_mesh(av,g,bcs,p)

      end if

!     Calculate cell areas and facet lengths
      call calc_areas(g,g2,g3)

!     Optional output call to inspect the mesh you have generated
      call write_output(av,g,1,'')

!     Check that the areas and projected lengths are correct
      call check_mesh(g)

!     Set the initial guess on the coarsest grid and interpolate it to finer
!     levels before time marching.
      call flow_guess(av,g3,bcs,2)
      ! call interpolate_grid(g3,g2)
      ! call interpolate_grid(g2,g)

!     Optional output call to inspect the initial guess of the flowfield
      call write_output(av,g,2,'')

!     Open file to store the convergence history. This is human readable during
!     a long run by using "tail -f conv_example.csv" in a terminal window
      open(unit=3,file='conv_' // av%casename // '.csv')

!     Initialise the "stopit" file, during long runs you can request an output
!     is written by setting the value to 1, or to terminate the calculation if
!     set to 2
      open(unit=11,file='stopit')
      write(11,*) 0; close(11);

!     March on each level in turn, coarsest first.
      nrkuts = 4

      do ilevel = 3, 1, -1
          select case (ilevel)
          case (3)
              current_grid => g3
              level_name = 'coarse'
          case (2)
              current_grid => g2
              level_name = 'middle'
          case (1)
              current_grid => g
              level_name = 'fine'
          end select

          write(6,*) 'Starting ', trim(level_name), ' mesh: ', &
              current_grid%ni, ' x ', current_grid%nj, ' nodes'
          call set_timestep(av,current_grid,bcs)

          do nstep = 1, av%nsteps

!         Update record of nstep to use in subroutines
              av%nstep = nstep
              current_grid%ro_start = current_grid%ro
              current_grid%roe_start = current_grid%roe
              current_grid%rovx_start = current_grid%rovx
              current_grid%rovy_start = current_grid%rovy

              do nrkut = 1, nrkuts

                  av%dt = av%dt_total / (1 + nrkuts - nrkut)

!           Calculate secondary flow variables used in conservation equations
                  call set_secondary(av,current_grid)

!           Apply inlet and outlet values at the boundaries of the domain
                  call apply_bconds(av,current_grid,bcs)

!           Perform the timestep to update the primary flow variables
                  call euler_iteration(av,current_grid)
          
              end do

!         Write out summary every "nconv" steps and update "davg" and "dmax" 
              if(mod(av%nstep,nconv) == 0) then
                  call check_conv(av,current_grid,d_avg,d_max)
              end if

!         Check the solution hasn't diverged or a stop has been requested 
!         every "ncheck" steps
              if(mod(av%nstep,ncheck) == 0) then
                  call check_stop(av,current_grid)
              end if

!         Stop marching if converged to the desired tolerance "conlim"
              if(d_max < av%d_max .and. d_avg < av%d_avg) then
                  write(6,*) 'Calculation converged on mesh level', ilevel, &
                      'in', nstep,'iterations'
                  exit
              end if

          end do

          call write_output(av,current_grid,3,trim(level_name))
          if (ilevel == 1) call write_output(av,current_grid,3,'')

          if (ilevel == 3) call interpolate_grid(g3,g2)
          if (ilevel == 2) call interpolate_grid(g2,g)
      end do

!     Calculation finished, call "write_output" to write the final, not 
!     necessarily converged flowfield
      write(6,*) 'Calculation completed on all mesh levels'
!
!     Close open convergence history file
      close(3)

      end program solver


