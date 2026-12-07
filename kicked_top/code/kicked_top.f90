
! kicked_top.f90 -- the quantum kicked top: classical limit, Loschmidt echo,
!                   quasienergy spectrum.
!
! Model:  U = exp(-i kappa Jz^2 / 2j) * exp(-i beta Jx)
!         (twist about z by an angle proportional to z, then rotation about x)
! Classical limit j -> infinity: a map on the unit sphere
!         (twist about z by kappa*z, then rotate about x by beta).
!
! Self-checks printed at runtime (all should pass to machine precision):
!   * Jacobi eigensolver residual  max|Jx v_k - lam_k v_k|
!   * eigenvector orthogonality    max|v_k . v_m| (k /= m)
!   * coherent state:  <Jz>  vs  j*cos(theta0)
!   * norm drift of both echo branches (unitarity)
!
! Run:      ./kicked_top [input_file]     (default: input.nml)
! Compile:  gfortran -O2 -o kicked_top kicked_top.f90
!
! Output files (headers start with '#'):
!   lyap.dat      : # n lambda        (running Lyapunov exponent, classical)
!   sphere.dat    : # x y z           (stroboscopic points on the sphere)
!   fidelity.dat  : # n F             (Loschmidt echo, THE file of this section)
!   umatrix.dat   : # N               then N rows x N cols of "re im" pairs
!                   (Floquet matrix U, for the spacing exercise in Python)

module top_mod
   implicit none
   integer :: j, N                        ! spin quantum number, dim = 2j+1
   real(8) :: kappa, beta                 ! twist strength, rotation angle
   real(8) :: theta0, phi0, dbeta          ! coherent-state direction, perturbation
   integer :: nkicks, stride, ntraj, seed
   logical :: classical, echo, spectrum
   real(8), allocatable :: V(:, :)         ! eigenvectors of Jx (real orthogonal)
   real(8), allocatable :: lam(:)          ! eigenvalues of Jx
   complex(8), allocatable :: twist(:)     ! exp(-i kappa m^2 / 2j)
   complex(8), allocatable :: rot1(:), rot2(:)   ! exp(-i beta lam), exp(-i(beta+dbeta) lam)
   integer(8) :: lcg_state

contains

   ! -------------------------------------------------------------- RNG
   ! tiny LCG (same as the kicked-rotor code): enough for IC sampling
   real(8) function urand()
      lcg_state = mod(lcg_state*6364136223846793005_8 + 1442695040888963407_8, 2_8**62)
      urand = real(lcg_state, 8)/real(2_8**62, 8)
   end function urand

   ! ------------------------------------------------------- Jacobi eig
   ! Diagonalize a real symmetric matrix A (destroyed) -> V (orthogonal),
   ! eigenvalues on the final diagonal.  Cyclic Jacobi, textbook rotation:
   !   J(p,p)=c, J(p,q)=s, J(q,p)=-s, J(q,q)=c ;  A' = J^T A J ;  V' = V J
   subroutine jacobi_eig(A, Vmat, d)
      real(8), intent(inout) :: A(:, :)
      real(8), intent(out) :: Vmat(:, :)
      real(8), intent(out) :: d(:)
      integer :: n, p, q, r, sweep
      real(8) :: app, aqq, apq, th, t, c, s, arp, arq, vrp, vrq, off, tol
      n = size(A, 1)
      Vmat = 0.0_8
      do r = 1, n
         Vmat(r, r) = 1.0_8
      end do
      tol = 1.0e-13_8
      do sweep = 1, 60
         off = 0.0_8
         do p = 1, n - 1
            do q = p + 1, n
               off = off + A(p, q)**2
            end do
         end do
         if (off < tol*tol) exit
         do p = 1, n - 1
            do q = p + 1, n
               apq = A(p, q)
               if (abs(apq) < 1.0e-300_8) cycle
               ! rotation angle: tan(2 phi) = 2 apq / (aqq - app)
               th = 0.5_8*(A(q, q) - A(p, p))/apq
               t = sign(1.0_8, th)/(abs(th) + sqrt(th*th + 1.0_8))
               c = 1.0_8/sqrt(t*t + 1.0_8)
               s = t*c
               app = A(p, p); aqq = A(q, q)
               A(p, p) = c*c*app - 2.0_8*s*c*apq + s*s*aqq
               A(q, q) = s*s*app + 2.0_8*s*c*apq + c*c*aqq
               A(p, q) = 0.0_8; A(q, p) = 0.0_8
               do r = 1, n
                  if (r /= p .and. r /= q) then
                     arp = A(r, p); arq = A(r, q)
                     A(r, p) = c*arp - s*arq; A(p, r) = A(r, p)
                     A(r, q) = s*arp + c*arq; A(q, r) = A(r, q)
                  end if
               end do
               do r = 1, n
                  vrp = Vmat(r, p); vrq = Vmat(r, q)
                  Vmat(r, p) = c*vrp - s*vrq
                  Vmat(r, q) = s*vrp + c*vrq
               end do
            end do
         end do
      end do
      do r = 1, n
         d(r) = A(r, r)
      end do
   end subroutine jacobi_eig

   ! ------------------------------------------------------------- setup
   subroutine allocate_all()
      integer :: k, m
      real(8), allocatable :: A(:, :)
      real(8) :: resid, ortho
      complex(8), allocatable :: w(:)
      N = 2*j + 1
      allocate (A(N, N), V(N, N), lam(N), twist(N), rot1(N), rot2(N), w(N))
      ! Jx in the |m> basis: real symmetric tridiagonal,
      !   <m|Jx|m-1> = 0.5*sqrt((j+m)(j-m+1))
      A = 0.0_8
      do k = 2, N
         m = k - j - 1
         A(k, k - 1) = 0.5_8*sqrt(real((j + m)*(j - m + 1), 8))
         A(k - 1, k) = A(k, k - 1)
      end do
      call jacobi_eig(A, V, lam)
      ! self-checks: rebuild Jx (jacobi destroyed A) and test the eigensystem
      A = 0.0_8
      do k = 2, N
         m = k - j - 1
         A(k, k - 1) = 0.5_8*sqrt(real((j + m)*(j - m + 1), 8))
         A(k - 1, k) = A(k, k - 1)
      end do
      resid = 0.0_8
      do k = 1, N
         w = matmul(A, V(:, k))
         resid = max(resid, maxval(abs(w - lam(k)*cmplx(V(:, k), 0.0_8))))
      end do
      ortho = 0.0_8
      do k = 1, N
         do m = 1, N
            if (m /= k) ortho = max(ortho, abs(dot_product(V(:, k), V(:, m))))
         end do
      end do
      print '(a,es10.2)', 'Jacobi residual max|Jx v - lam v|      = ', resid
      print '(a,es10.2)', 'orthogonality max|v_k . v_m| (k/=m)    = ', ortho
      ! phases: m runs -j..j in row k = m+j+1
      do k = 1, N
         m = k - j - 1
         twist(k) = cmplx(cos(kappa*m*m/(2.0_8*j)), -sin(kappa*m*m/(2.0_8*j)), 8)
         rot1(k) = cmplx(cos(beta*lam(k)), -sin(beta*lam(k)), 8)
         rot2(k) = cmplx(cos((beta + dbeta)*lam(k)), -sin((beta + dbeta)*lam(k)), 8)
      end do
      deallocate (A, w)
   end subroutine allocate_all

   ! -------------------------------------------------- one Floquet step
   ! psi -> U psi   (U = diag(twist) * V * diag(rot) * V^T),  O(N^2)
   subroutine step_psi(psi, rot)
      complex(8), intent(inout) :: psi(:)
      complex(8), intent(in) :: rot(:)
      complex(8), allocatable :: w(:)
      integer :: k, l
      allocate (w(N))
      psi = twist*psi                       ! twist about z (diagonal)
      do l = 1, N                            ! w = V^T psi
         w(l) = cmplx(dot_product(V(:, l), real(psi, 8)), &
                      dot_product(V(:, l), aimag(psi)), 8)
      end do
      w = rot*w                              ! rotation about x
      do k = 1, N                            ! psi = V w
         psi(k) = cmplx(dot_product(V(k, :), real(w, 8)), &
                        dot_product(V(k, :), aimag(w)), 8)
      end do
      deallocate (w)
   end subroutine step_psi

   ! ------------------------------------------- coherent state |theta,phi>
   ! coefficients in |m>, computed in log space (no overflow for any j)
   subroutine coherent_state(psi, th, ph)
      complex(8), intent(out) :: psi(:)
      real(8), intent(in) :: th, ph
      real(8), allocatable :: lnf(:), logc(:)
      integer :: k, m, i
      real(8) :: mx
      allocate (lnf(0:2*j), logc(N))
      lnf(0) = 0.0_8
      do i = 1, 2*j
         lnf(i) = lnf(i - 1) + log(real(i, 8))
      end do
      do k = 1, N
         m = k - j - 1
         logc(k) = 0.5_8*(lnf(2*j) - lnf(j + m) - lnf(j - m)) &
                   + (j + m)*log(abs(cos(0.5_8*th))) + (j - m)*log(abs(sin(0.5_8*th)))
      end do
      mx = maxval(logc)
      do k = 1, N
         m = k - j - 1
         psi(k) = exp(logc(k) - mx)*cmplx(cos(ph*(j - m)), -sin(ph*(j - m)), 8)
      end do
      psi = psi/sqrt(real(dot_product(psi, psi), 8))
      deallocate (lnf, logc)
   end subroutine coherent_state

   ! ---------------------------------------------- classical sphere map
   ! twist about z by kappa*z, then rotation about x by beta
   subroutine cstep(x, y, z)
      real(8), intent(inout) :: x, y, z
      real(8) :: ang, ca, sa, cb, sb, x0, y0
      ang = kappa*z
      ca = cos(ang); sa = sin(ang)
      x0 = x; y0 = y
      x = ca*x0 - sa*y0
      y = sa*x0 + ca*y0
      cb = cos(beta); sb = sin(beta)
      y0 = y; ang = z
      y = cb*y0 - sb*ang
      z = sb*y0 + cb*ang
   end subroutine cstep

   ! ------------------------------------------------ classical routines
   subroutine run_classical()
      integer :: n, it, i2, u
      real(8) :: x, y, z, x2, y2, z2, d0, dd, s
      ! (a) running Lyapunov exponent -> lyap.dat (two-particle, renormalized)
      x = sin(theta0)*cos(phi0); y = sin(theta0)*sin(phi0); z = cos(theta0)
      x2 = x + 1.0e-9_8; y2 = y; z2 = z
      d0 = 1.0e-9_8; s = 0.0_8
      open (newunit=u, file='lyap.dat', status='replace')
      write (u, '(a)') '# n lambda'
      do n = 1, nkicks
         call cstep(x, y, z)
         call cstep(x2, y2, z2)
         dd = sqrt((x2 - x)**2 + (y2 - y)**2 + (z2 - z)**2)
         s = s + log(dd/d0)
         x2 = x + (x2 - x)*d0/dd; y2 = y + (y2 - y)*d0/dd; z2 = z + (z2 - z)*d0/dd
         if (mod(n, stride) == 0) write (u, '(i0, 1x, es23.15)') n, s/n
      end do
      close (u)
      print '(a,f8.4)', 'lambda(nkicks) = ', s/nkicks
      ! (b) phase portrait on the sphere -> sphere.dat
      open (newunit=u, file='sphere.dat', status='replace')
      write (u, '(a)') '# x y z'
      do it = 1, ntraj
         z = 2.0_8*urand() - 1.0_8           ! uniform IC on the sphere
         x = sqrt(1.0_8 - z*z)*cos(2.0_8*acos(-1.0_8)*urand())
         y = sqrt(1.0_8 - z*z)*sin(2.0_8*acos(-1.0_8)*urand())
         do n = 1, nkicks/stride
            do i2 = 1, stride
               call cstep(x, y, z)
            end do
            write (u, '(3(1x, es23.15))') x, y, z
         end do
      end do
      close (u)
      print '(a)', 'Data saved: lyap.dat, sphere.dat'
   end subroutine run_classical

   ! ------------------------------------------------------ Loschmidt echo
   ! F(n) = |<psi0| U~^dag n  U^n |psi0>|^2
   ! computed as the overlap of  psi0 evolved with U  and  psi0 evolved with U~
   ! (U~ = same twist, rotation beta+dbeta): two states, O(N^2) per kick.
   subroutine run_echo()
      complex(8), allocatable :: psi0(:), chi(:), eta(:)
      integer :: n, k, m, u
      real(8) :: nrm, jz
      allocate (psi0(N), chi(N), eta(N))
      call coherent_state(psi0, theta0, phi0)
      ! self-check: <Jz> of a coherent state = j cos(theta0)
      jz = 0.0_8
      do k = 1, N
         m = k - j - 1
         jz = jz + abs(psi0(k))**2*m
      end do
      print '(a,f10.4,a,f10.4)', 'coherent-state check: <Jz> = ', jz, &
         '   j*cos(theta0) = ', j*cos(theta0)
      chi = psi0; eta = psi0
      open (newunit=u, file='fidelity.dat', status='replace')
      write (u, '(a)') '# n F'
      do n = 0, nkicks
         write (u, '(i0, 1x, es23.15)') n, abs(dot_product(eta, chi))**2
         call step_psi(chi, rot1)
         call step_psi(eta, rot2)
      end do
      close (u)
      nrm = abs(dot_product(chi, chi) - 1.0_8)
      print '(a,es10.2)', 'norm drift of the echo branches (<1e-12 ok) = ', nrm
      print '(a)', 'Data saved: fidelity.dat'
      print '(a,i0)', 'Hilbert dimension 2j+1 = ', N
      print '(a,es10.2)', 'expected fidelity floor 1/(2j+1) = ', 1.0_8/real(N, 8)
      deallocate (psi0, chi, eta)
   end subroutine run_echo

   ! ---------------------------------------------- Floquet matrix for RMT
   ! writes U = diag(twist) * V * diag(rot1) * V^T  -> umatrix.dat
   ! (use j <= 250 here: the file is O(N^2) and the products are O(N^3))
   subroutine run_spectrum()
      complex(8), allocatable :: U(:, :), B(:, :)
      integer :: a, b, c, u
      real(8) :: t0, t1
      allocate (U(N, N), B(N, N))
      call cpu_time(t0)
      do b = 1, N                          ! B = V * diag(rot1)
         B(:, b) = V(:, b)*rot1(b)
      end do
      do c = 1, N                          ! U = diag(twist) * V * B
         do a = 1, N
            U(a, c) = twist(a)*cmplx(dot_product(V(a, :), real(B(:, c))), &
                                      dot_product(V(a, :), aimag(B(:, c))), 8)
         end do
      end do
      call cpu_time(t1)
      open (newunit=u, file='umatrix.dat', status='replace')
      write (u, '(a,i0)') '# N = ', N
      do a = 1, N
         do c = 1, N
            write (u, '(2(1x, es23.15))', advance='no') real(U(a, c)), aimag(U(a, c))
         end do
         write (u, '(a)') ''
      end do
      close (u)
      print '(a,f8.2,a)', 'U built and written (', t1 - t0, ' s)'
      print '(a)', 'Data saved: umatrix.dat (diagonalize it in Python for spacings)'
      deallocate (U, B)
   end subroutine run_spectrum

end module top_mod

! ----------------------------------------------------------------------
program kicked_top
   use top_mod
   implicit none
   ! local namelist variables (same pattern as kicked_rotor.f90), then copied
   ! into the module variables after reading
   real(8) :: kappa_l, beta_l, theta0_l, phi0_l, dbeta_l
   integer :: j_l, nkicks_l, stride_l, ntraj_l, seed_l
   logical :: classical_l, echo_l, spectrum_l
   character(256) :: fname
   integer :: u, ios
   namelist /top/ kappa_l, beta_l, j_l
   namelist /initial/ theta0_l, phi0_l, dbeta_l, seed_l
   namelist /simulation/ nkicks_l, stride_l, ntraj_l, classical_l, echo_l, spectrum_l

   ! defaults (all three namelists)
   kappa_l = 3.0_8; beta_l = acos(-1.0_8)/2.0_8; j_l = 200
   theta0_l = 1.1_8; phi0_l = 0.7_8; dbeta_l = 0.005_8; seed_l = 12345
   nkicks_l = 2000; stride_l = 10; ntraj_l = 20
   classical_l = .false.; echo_l = .true.; spectrum_l = .false.

   call get_command_argument(1, fname)
   if (len_trim(fname) == 0) fname = 'input.nml'
   open (newunit=u, file=trim(fname), status='old', action='read', iostat=ios)
   if (ios /= 0) then
      print '(a)', 'ERROR: cannot open '//trim(fname)
      stop 1
   end if
   read (u, nml=top, iostat=ios)
   if (ios /= 0) then
      print '(a)', 'ERROR: bad or missing &top namelist'
      stop 1
   end if
   read (u, nml=initial, iostat=ios)
   if (ios /= 0) then
      print '(a)', 'ERROR: bad or missing &initial namelist'
      stop 1
   end if
   read (u, nml=simulation, iostat=ios)
   if (ios /= 0) then
      print '(a)', 'ERROR: bad or missing &simulation namelist'
      stop 1
   end if
   close (u)

   ! copy into the module
   kappa = kappa_l; beta = beta_l; j = j_l
   theta0 = theta0_l; phi0 = phi0_l; dbeta = dbeta_l; seed = seed_l
   nkicks = nkicks_l; stride = stride_l; ntraj = ntraj_l
   classical = classical_l; echo = echo_l; spectrum = spectrum_l
   lcg_state = int(seed, 8)

   print '(a,i0,a,f6.2,a,f8.4)', 'kicked top: j = ', j, '  kappa = ', kappa, '  beta = ', beta
   print '(a,es10.2)', 'perturbation dbeta = ', dbeta
   if (spectrum .and. j > 250) then
      print '(a)', 'WARNING: spectrum mode with j > 250 is slow and writes a big file.'
      print '(a)', '         Recommended: j <= 250 for the spacing exercise.'
   end if

   call allocate_all()
   if (classical) call run_classical()
   if (echo) call run_echo()
   if (spectrum) call run_spectrum()

end program kicked_top
