!
!     CalculiX - A 3-dimensional finite element program
!              Copyright (C) 1998-2015 Guido Dhondt
!
!     This program is free software; you can redistribute it and/or
!     modify it under the terms of the GNU General Public License as
!     published by the Free Software Foundation(version 2);
!
!
!     This program is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with this program; if not, write to the Free Software
!     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.
!
      subroutine coriolissolve(cc,nev,x,eigcorio,d,nevcomplex)
!
!     solves for the complex eigenfrequencies due to Coriolis
!     forces
!
!     the reduced problem in the space of the nev real eigenmodes is
!
!       Q(omega)*b = (D - omega**2*I + i*omega*G)*b = 0
!
!     with D=diag(d) and G=cc. With y=omega*b it is equivalent to the
!     linear eigenvalue problem of size 2*nev
!
!       | 0     I  | |b|         |b|
!       |          | | | = omega | |
!       | D    i*G | |y|         |y|
!
!     which is solved directly with LAPACK zgeev; this yields all
!     2*nev roots at once, without starting values or tolerances.
!     To improve the scaling the problem is solved for nu=omega/s with
!     s=sqrt(max|d|), i.e. with D/s**2 and G/s.
!
!     The roots come in groups (omega,-omega,conjg(omega),
!     -conjg(omega)). Of each such group only the roots with positive
!     real part are kept; of roots on the imaginary axis the one with
!     positive imaginary part, of roots equal to zero every second
!     one. This leaves nev roots, of which the nevcomplex smallest in
!     size are returned.
!
!     INPUT:
!
!     cc                 reduced Coriolis matrix G (nev x nev)
!     nev                number of real eigenmodes
!     d                  eigenvalues (omega**2) of the real eigenmodes
!     nevcomplex         number of requested complex eigenfrequencies
!
!     OUTPUT:
!
!     eigcorio           complex eigenfrequencies, ascending in size
!     x                  corresponding eigenvectors b, normalized such
!                        that their largest component is 1 (as in
!                        dlzit)
!     nevcomplex         number of complex eigenfrequencies found
!
      implicit none
!
      integer nev,nevcomplex,nevcomplexmax,m,i,j,k,l,info,
     &  lwork,nkeep,nzero,nzerokept,ipos
!
      integer, dimension(:), allocatable :: ikeep,isort
!
      real*8 cc(nev,*),d(*),s,dmax,gmax,tol,size,rmax,denom
!
      real*8, dimension(:), allocatable :: rwork,xsize
!
      complex*16 x(nev,*),eigcorio(*),omega,res,piv
!
      complex*16, dimension(:), allocatable :: w,work
      complex*16, dimension(:,:), allocatable :: h,vr,vl
!
      nevcomplexmax=nevcomplex
      nevcomplex=0
      m=2*nev
!
!     scaling factor
!
      dmax=0.d0
      do i=1,nev
         dmax=max(dmax,dabs(d(i)))
      enddo
      gmax=0.d0
      do j=1,nev
         do i=1,nev
            gmax=max(gmax,dabs(cc(i,j)))
         enddo
      enddo
      if(dmax.gt.0.d0) then
         s=dsqrt(dmax)
      elseif(gmax.gt.0.d0) then
         s=gmax
      else
         s=1.d0
      endif
!
!     setting up the linearized problem (scaled)
!
      allocate(h(m,m))
      allocate(vr(m,m))
      allocate(vl(1,1))
      allocate(w(m))
      allocate(rwork(2*m))
!
      do j=1,m
         do i=1,m
            h(i,j)=(0.d0,0.d0)
         enddo
      enddo
      do i=1,nev
         h(i,nev+i)=(1.d0,0.d0)
         h(nev+i,i)=d(i)/(s*s)*(1.d0,0.d0)
         do j=1,nev
            h(nev+i,nev+j)=cc(i,j)/s*(0.d0,1.d0)
         enddo
      enddo
!
!     workspace query
!
      allocate(work(1))
      lwork=-1
      call zgeev('N','V',m,h,m,w,vl,1,vr,m,work,lwork,rwork,info)
      if(info.ne.0) then
         write(*,*) '*ERROR in coriolissolve: workspace query'
         write(*,*) '       of zgeev failed; info=',info
         call exit(201)
      endif
      lwork=max(1,int(dreal(work(1))))
      deallocate(work)
      allocate(work(lwork))
!
!     solving for all 2*nev roots
!
      call zgeev('N','V',m,h,m,w,vl,1,vr,m,work,lwork,rwork,info)
      if(info.ne.0) then
         write(*,*) '*ERROR in coriolissolve: zgeev failed;'
         write(*,*) '       info=',info
         call exit(201)
      endif
      deallocate(work)
      deallocate(rwork)
      deallocate(vl)
      deallocate(h)
!
!     selecting one root of each group (omega,-conjg(omega)); the
!     roots are still scaled (nu=omega/s)
!
      allocate(ikeep(m))
      allocate(xsize(m))
      allocate(isort(m))
!
      tol=1.d-8
      nkeep=0
      nzero=0
      nzerokept=0
!
!     roots equal to zero
!
      do i=1,m
         if(cdabs(w(i)).le.tol) nzero=nzero+1
      enddo
!
      do i=1,m
         if(cdabs(w(i)).le.tol) then
            if(nzerokept.lt.(nzero+1)/2) then
               nzerokept=nzerokept+1
               nkeep=nkeep+1
               ikeep(nkeep)=i
            endif
         elseif(dreal(w(i)).gt.tol) then
            nkeep=nkeep+1
            ikeep(nkeep)=i
         elseif((dabs(dreal(w(i))).le.tol).and.
     &          (dimag(w(i)).gt.0.d0)) then
            nkeep=nkeep+1
            ikeep(nkeep)=i
         endif
      enddo
!
      if(nkeep.ne.nev) then
         write(*,*) '*WARNING in coriolissolve: the number of'
         write(*,*) '         selected roots is',nkeep
         write(*,*) '         instead of',nev
         write(*,*)
      endif
!
!     sorting the selected roots according to their size
!
      do i=1,nkeep
         xsize(i)=cdabs(w(ikeep(i)))
         isort(i)=ikeep(i)
      enddo
      call dsort(xsize,isort,nkeep,2)
!
!     storing the nevcomplexmax smallest roots and their eigenvectors
!
      nevcomplex=min(nkeep,nevcomplexmax)
      rmax=0.d0
!
      do k=1,nevcomplex
         ipos=isort(k)
         omega=w(ipos)*s
         eigcorio(k)=omega
!
!        eigenvector b: first half of the eigenvector of the
!        linearized problem; normalized such that the component
!        with the largest |real|+|imag| is 1 (as in dlzit)
!
         size=0.d0
         piv=(1.d0,0.d0)
         do i=1,nev
            if(dabs(dreal(vr(i,ipos)))+dabs(dimag(vr(i,ipos)))
     &           .ge.size) then
               size=dabs(dreal(vr(i,ipos)))+dabs(dimag(vr(i,ipos)))
               piv=vr(i,ipos)
            endif
         enddo
         do i=1,nev
            x(i,k)=vr(i,ipos)/piv
         enddo
!
!        relative residual |Q(omega)*b| / (|D|+|omega|*|G|+|omega|**2)
!        (|b|=1 in the maximum norm)
!
         denom=dmax+cdabs(omega)*gmax+cdabs(omega)**2
         if(denom.eq.0.d0) denom=1.d0
         do i=1,nev
            res=(d(i)-omega*omega)*x(i,k)
            do l=1,nev
               res=res+omega*cc(i,l)*(0.d0,1.d0)*x(l,k)
            enddo
            rmax=max(rmax,cdabs(res)/denom)
         enddo
      enddo
!
      if(rmax.gt.1.d-8) then
         write(*,*) '*WARNING in coriolissolve: large relative'
         write(*,*) '         residual of the complex eigenvalue'
         write(*,*) '         problem:',rmax
         write(*,*)
      endif
!
      deallocate(ikeep)
      deallocate(xsize)
      deallocate(isort)
      deallocate(w)
      deallocate(vr)
!
      if(nevcomplex.lt.nevcomplexmax) then
         write(*,*) '*WARNING in coriolissolve: not all requested'
         write(*,*) '         eigenvalues found'
         write(*,*) '         number of requested eigenvalues:',
     &       nevcomplexmax
         write(*,*) '         number of eigenvalues found:',nevcomplex
         write(*,*)
      endif
!
      return
      end
