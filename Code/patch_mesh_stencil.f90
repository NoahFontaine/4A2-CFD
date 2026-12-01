      
      module patch_mesh_stencil
      contains

      subroutine patch_mesh(av,g,p)

!     Average the primary flow variables at each pair of coincident patch nodes.

!     Explicitly declare the required variables
      use types
      implicit none
      type(t_appvars), intent(in) :: av
      type(t_grid), intent(inout) :: g(:)
      type(t_match), intent(in) :: p(:)
      integer :: m, k, n_1, n_2, i_1, j_1, i_2, j_2
      real :: ro_avg, roe_avg, rovx_avg, rovy_avg

!     Loop over each patch
      do m = 1, av%nm
!         Block number on the first side and second side of the patch
          n_1 = p(m)%n_1
          n_2 = p(m)%n_2

!         Loop over each node in the patch
          do k = 1, p(m)%nk
!             Find the i and j index of each node of each side of the patch
              i_1 = p(m)%i_1(k); j_1 = p(m)%j_1(k)
              i_2 = p(m)%i_2(k); j_2 = p(m)%j_2(k)

!             Average the values on each side of each patch
              ro_avg = 0.5 * (g(n_1)%ro(i_1,j_1) + g(n_2)%ro(i_2,j_2))
              roe_avg = 0.5 * (g(n_1)%roe(i_1,j_1) + g(n_2)%roe(i_2,j_2))
              rovx_avg = 0.5 * (g(n_1)%rovx(i_1,j_1) + g(n_2)%rovx(i_2,j_2))
              rovy_avg = 0.5 * (g(n_1)%rovy(i_1,j_1) + g(n_2)%rovy(i_2,j_2))

!             Make this average value the value of each side
              g(n_1)%ro(i_1,j_1) = ro_avg
              g(n_2)%ro(i_2,j_2) = ro_avg
              g(n_1)%roe(i_1,j_1) = roe_avg
              g(n_2)%roe(i_2,j_2) = roe_avg
              g(n_1)%rovx(i_1,j_1) = rovx_avg
              g(n_2)%rovx(i_2,j_2) = rovx_avg
              g(n_1)%rovy(i_1,j_1) = rovy_avg
              g(n_2)%rovy(i_2,j_2) = rovy_avg
          end do
      end do

      end subroutine patch_mesh

      end module patch_mesh_stencil
