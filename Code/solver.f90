
      program solver

!     The main body of the CFD solver, calls all subroutines to march towards a
!     flow solution

!     Change to the directory you want to run your case within and execute with
!     "path_to_solver/solver.x < input_casename.txt" to run with screen output
!     or "path_to_solver/solver.x < input_casename.txt > log_casename.txt &" to
!     run in the background

!     Use derived data types defined in a separate module
      use types
      use check_conv_stencil
      use read_mesh_stencil
      use check_stop_stencil
      use write_output_stencil
      use apply_bconds_stencil
      use patch_mesh_stencil

!     Don't use historical implicit variable naming
      implicit none

!     Explicitly declare the required variables
      type(t_appvars) :: av
      type(t_bconds) :: bcs
      type(t_match), allocatable :: p(:)
      type(t_geometry) :: geom
      type(t_grid), allocatable :: g(:)
      real :: d_max = 1, d_avg = 1, d_avg_previous = 1000
      integer :: nstep, nrkut, nconv = 5, ntime = 5, ncheck = 5, nconvergence = 1000, nrkuts = 4, i

!     Read in the data on the run settings
      call read_settings(av,bcs)

!     Determine whether to generate the mesh within this Fortran program or read
!     it directly from a binary file written in Python
      if(av%ni /= -1) then
          av%nn = 1
          allocate(g(1))
!         Now the size of the grid is known, the space in memory can be 
!         allocated within the grid type
          call allocate_arrays(av,g(1),bcs)

!         Read in the case geometry
          call read_geom(av,geom)

!         Set up the mesh coordinates, interpolated between the geometry curves
          call generate_mesh(geom,g(1))

      else 
!         Read the mesh coordinates directly from file - used for extension
          call read_mesh(av,g,bcs,p)
          write(6,*) 'Running extension C with', size(g), 'blocks in the mesh'
      end if

      do i = 1, av%nn
!         Calculate cell areas and facet lengths
          call calc_areas(g(i))
      end do
      
      do i = 1, av%nn
!         Optional output call to inspect the mesh you have generated
          call write_output(av,g,bcs,1)
      end do

      do i = 1, av%nn
!         Check that the areas and projected lengths are correct
          call check_mesh(g(i))
      end do

!     Calculate the initial guess of the flowfield in the domain. There are two
!     options that can be chosen with the input argument "guesstype":
!         1. Uniform flow properties when "guesstype = 1", this is completed
!            for you already, it will allow you to get the solver started but
!            convergence will take more iterations.
!         2. A 1D varying flowfield when "guesstype = 2", assuming isentropic
!            flow in the i-direction allows a calculation of a better
!            approximation to the converged flowfield and so the time to
!            solution will be reduced. You will need to complete this option.
      do i = 1, av%nn
          call flow_guess(av,g(i),bcs,2)
      end do

      !     Patch the mesh blocks together
      if (av%nm > 0) then
            call patch_mesh(av,g,p)
      end if

!     Optional output call to inspect the initial guess of the flowfield
      call write_output(av,g,bcs,2)

!     Set the length of the timestep, initially this is a constant based on a 
!     conservative guess of the mach number
      do i = 1, av%nn
          call set_secondary(av,g(i))
          call set_timestep(av,g(i),bcs)
      end do

!     Open file to store the convergence history. This is human readable during
!     a long run by using "tail -f conv_example.csv" in a terminal window
      open(unit=3,file='conv_' // av%casename // '.csv')

!     Initialise the "stopit" file, during long runs you can request an output
!     is written by setting the value to 1, or to terminate the calculation if
!     set to 2
      open(unit=11,file='stopit')
      write(11,*) 0; close(11);

!     Start the time stepping do loop for "nsteps". This is now the heart of the
!     program, you should aim to program anything inside this loop to operate as
!     efficiently as you can.
!     IMPROVEMENT 1 
      nrkuts = 4

      march_loop: do nstep = 1, av%nsteps

          do i = 1, av%nn

!             Update record of nstep to use in subroutines
              av%nstep = nstep
              if(mod(av%nstep,ntime) == 0) then
                  ! call set_secondary(av,g(i))
                  call set_timestep(av,g(i),bcs)
              end if
              g(i)%ro_start = g(i)%ro
              g(i)%roe_start = g(i)%roe
              g(i)%rovx_start = g(i)%rovx
              g(i)%rovy_start = g(i)%rovy

!             Low-storage four-stage Runge-Kutta sequence. Each stage advances
!             from the solution saved at the start of the outer timestep.
              do nrkut = 1, nrkuts

!               Stages use dt/4, dt/3, dt/2 and dt, in that order.
                g(i)%dt = g(i)%dt_total / (1 + nrkuts - nrkut)

!               Calculate secondary flow variables used in conservation equations
                call set_secondary(av,g(i))

!               Apply inlet and outlet values at the boundaries of the domain
                call apply_bconds(av,g,bcs)

!               Perform the timestep to update the primary flow variables
                call euler_iteration(av,g(i))
          
              end do
          end do
!         Patch the meshes together for the extension    
          if (av%nm > 0) call patch_mesh(av,g,p)
      
!         Write out summary every "nconv" steps and update "davg" and "dmax" 
          do i = 1, av%nn
              if(mod(av%nstep,nconv) == 0) then
                  call check_conv(av,g,d_avg,d_max)
              end if
          end do

!         Check the solution hasn't diverged or a stop has been requested 
!         every "ncheck" steps
          if(mod(av%nstep,ncheck) == 0) then
          call check_stop(av,g,bcs)
          end if

!         Stop marching if converged to the desired tolerance "conlim"
          if(d_max < av%d_max .and. d_avg < av%d_avg) then
            write(6,*) 'Calculation converged in', nstep,'iterations'
            exit march_loop
          end if

      !     if(mod(av%nstep,nconvergence) == 0) then
      !       if(d_avg > (0.98*d_avg_previous)) then
      !             write(6,*) 'Calculation stabilized in', nstep,'iterations'
      !             exit march_loop
      !       else
      !             write(6,*) 'Calculation not converged in', nstep,'iterations'
      !             write(6,*) d_avg, d_avg_previous
      !       end if
            
      !       d_avg_previous = d_avg
      !       write(6,*) 'Resetting d_avg_previous to', d_avg_previous
          
      !     end if


      end do march_loop

!     Calculation finished, call "write_output" to write the final, not 
!     necessarily converged flowfield
      write(6,*) 'Calculation completed after', av%nstep,'iterations'
      do i = 1, av%nn
            call write_output(av,g,bcs,3)
      end do
!
!     Close open convergence history file
      close(3)

      end program solver


