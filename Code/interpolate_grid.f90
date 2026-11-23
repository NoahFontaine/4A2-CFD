      subroutine interpolate_grid(coarse,fine)

      use types
      implicit none
      type(t_grid), intent(in) :: coarse
      type(t_grid), intent(inout) :: fine

      call interpolate_array(coarse%ro,fine%ro)
      call interpolate_array(coarse%roe,fine%roe)
      call interpolate_array(coarse%rovx,fine%rovx)
      call interpolate_array(coarse%rovy,fine%rovy)

      contains

      subroutine interpolate_array(coarse_values,fine_values)
      implicit none
      real, intent(in) :: coarse_values(:,:)
      real, intent(inout) :: fine_values(:,:)
      integer :: ni, nj

      ni = size(coarse_values,1)
      nj = size(coarse_values,2)

!     Walls and boundaries
      fine_values(1:2*ni-1:2,1:2*nj-1:2) = coarse_values
      fine_values(2:2*ni-2:2,1:2*nj-1:2) = 0.5 * (coarse_values(1:ni-1,:) + coarse_values(2:ni,:))
      fine_values(1:2*ni-1:2,2:2*nj-2:2) = 0.5 * (coarse_values(:,1:nj-1) + coarse_values(:,2:nj))
!     Main flow      
      fine_values(2:2*ni-2:2,2:2*nj-2:2) = 0.25 * &
          (coarse_values(1:ni-1,1:nj-1) + coarse_values(2:ni,1:nj-1) + &
           coarse_values(1:ni-1,2:nj) + coarse_values(2:ni,2:nj))
      end subroutine interpolate_array

      end subroutine interpolate_grid
