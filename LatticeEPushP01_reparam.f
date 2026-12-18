      implicit none
      integer Lx,Ly,nlxmax,nlymax,nlxmin,nlymin
      integer nlxmax2,nlymax2,nlxmin2,nlymin2
      parameter (Lx=6000,Ly=6000)
c     Linear system size
      integer nburst
      parameter (nburst=10)
c     Burst size
      double precision etaarticle, pdiffarticle
      parameter(etaarticle=150.d0,pdiffarticle=3750.d0)
      double precision eta, rsum,pdiff 
      parameter (eta=etaarticle/1.5d0,pdiff=pdiffarticle/1.5d0)
c     eta: attachment rate if the bacterium overlap with a phage. 
c     The diffusion in the colony is negligible, so should be high.  
c     it is quick - so set to hte fastest time scale compared
c     to other considered porcess
c     diffusion constant: lattice length ^2*rate
c     diffusion constant in water: ~0.5 microns^2/sec~1000 micron^2/(30 min) or so.  
c     Here we are setting it to the fastest time scale
      double precision radiEmpty
      integer nEmpty(Lx,Ly),irEmpty,iEtest
      parameter (irEmpty=100)
c     The growing front width is 200 microns. 
c     I was checking number of empty sites within the given radius. I keep this for the growth rate control proxi. 
c     also, radiEmpty will decide the distance I check the closest empty sites. 
      integer Bstate(Lx,Ly,2),BstateTEMP(2),BstateTEMP2(2)
c     Bstate: empry:0, sensitive:1 to 10, then divide
c     lysogen:11 to 20, then divide     
c     just infected:21-30 (affect lysogen cell division)
c     also decision making 
c     on the way to busrt: 32-40, burst at 40
c     Bstate(ix,iy,2): # of free phage
      double precision infect,burst,grow,decision,epsilon
      parameter (grow=10.d0,decision=10.d0,
     &     burst=9.d0/(2.2d0-0.1d0),epsilon=0.01d0)
c     grow: 10 step growth, so generation time is 1
c     decision: rate to move from the infected state, now set to 1/10 of the cell generation time. 
c     to lysogen or lysis. Double MOI in this state make it to lysogen.
c     epsilon: slow phage decision and burst
c     burst: 9 step to lysis rate. The total latency time from infection is 1/decision+9/burst.
      double precision px,py
c     probability to move one site from the highest empty direction
      double precision dt
      parameter(dt=1.d0/pdiff)
c     time step: should be less than 0.1 
      double precision r1,r2,g1,g2
      integer i,j,k,ix,iy,jx,jy,it,jjx,jjy,ixmin,ixmax,iymin,iymax
      integer iix,iiy
      integer tfinal
      integer nphage
      double precision taul,taua,tau,API,pinit,pi
      double precision time,x,y,x0,y0,x00,y00
      double precision poisson0,poisson1
      double precision monod
      external monod
c     38 min doubling time, std 7min (30 steps) (Is this generation time?)
c      latency 120min with std dev 18min. (40 steps)
c     Burst size ~30? Phage particles left there and picked by the bacteria?
c     phage diffusion rate: 0.1micron^2/s
c     =3.8 micron^2/doubling time  if lattice size is 2 micron,
c     then lattice size^2/doubling time
c     bacteria size at birth: ~3 micron,
c     so the length on average is about 4.5 micron
c     width 0.5 micron then area is about 2 micron.
c     decision making for lysogen: 4min
c     If we say generation time to be unit time, and cell size is 2 micron and unit length
c     latency is 2.2
c     diffusion constant is D=0.1*38*60=228 micron^2/generation=57 (2 micron)^2/genertion
c     decision making ~0.1 generation time

      call random_seed()
      pi=4.d0*datan(1.d0)
      write(6,*) pi

      tfinal=floor(40.d0/dt)*4
      Bstate=0
      API=0.01d0
      pinit=1.d5/(pi*(1500.d0**2))
      poisson0=exp(-API)
      poisson1=exp(-API)*API
      time=0.d0

      Bstate=0.d0

      radiEmpty=dble(irEmpty)-0.5d0

      iEtest=0
      x0=Lx/2
      y0=Ly/2
      do iy=Ly/2-irEmpty,Ly/2+irEmpty
         do ix=Lx/2-irEmpty,Lx/2+irEmpty
            x=ix
            y=iy
            if(sqrt((x-x0)**2+(y-y0)**2).lt.radiEmpty) then
               iEtest=iEtest+1
            end if
         end do
      end do
      nEmpty=iEtest
      write(6,*) iEtest

      nlxmax2=1
      nlymax2=1
      nlxmin2=Lx
      nlymin2=Ly

c     do ix=400,Lx-400
      do ix=1,Lx
c      do iy=Ly/2-20,Ly/2+20
         do iy=1,Ly
            x=ix
            y=iy
            x0=Lx/2
            y0=Ly/2
           if(sqrt((x-x0)**2+(y-y0)**2).lt.1500.d0) then
               call random_number(r1)
               if(r1.lt.pinit) then
                  call random_number(r1)
                  if(r1.lt.poisson0) then
c     no infection
                     call random_number(r1)     
                     Bstate(ix,iy,1)=1+int(r1*9)
                  elseif(r1.lt.poisson0+poisson1) then
                     call random_number(r1)                       
                     Bstate(ix,iy,1)=int(r1*8)+32
                  else
                     call random_number(r1)
                     Bstate(ix,iy,1)=11+int(r1*9)
                  end if
                  x00=ix
                  y00=iy
                  do jy=max(iy-irEmpty,1),min(iy+irEmpty,Ly)
                     do jx=max(ix-irEmpty,1),min(ix+irEmpty,Lx)
                        x=jx
                        y=jy
                        if(sqrt((x-x00)**2+(y-y00)**2).lt.radiEmpty)
     &                       then
                           nEmpty(jx,jy)=nEmpty(jx,jy)-1
                        end if
                     end do
                  end do
                  nlxmax2=max(nlxmax2,ix+10)
                  nlymax2=max(nlymax2,iy+10)
                  nlxmax2=min(nlxmax2,Lx)
                  nlymax2=min(nlymax2,Ly)
                  nlxmin2=min(nlxmin2,ix-10)
                  nlymin2=min(nlymin2,iy-10)
                  nlxmin2=max(nlxmin2,1)
                  nlymin2=max(nlymin2,1)            
               end if
            end if
         end do
      end do


      do it=1,tfinal
         nlxmax=nlxmax2
         nlymax=nlymax2
         nlxmin=nlxmin2
         nlymin=nlymin2
! c checking nEmpty
!       do iy=Ly/2-100,Ly/2+100
!          do ix=Lx/2-100,Lx/2+100
!             iEtest=0
!             x0=ix
!             y0=iy
!             do jy=max(iy-irEmpty,1),min(iy+irEmpty,Ly)
!                do jx=max(ix-irEmpty,1),min(ix+irEmpty,Lx)
!                   if(Bstate(jx,jy,1).eq.0) then    
!                   x=jx
!                   y=jy
!                   if(sqrt((x-x0)**2+(y-y0)**2).lt.radiEmpty) then
!                      iEtest=iEtest+1
!                   end if
!                end if
!                end do
!             end do
!             if(nEmpty(ix,iy).ne.iEtest) then
!                write(6,*) ix,iy, nEmpty(ix,iy),iEtest
!                stop
!             end if   
!          end do
!       end do
! cccccccccccc check done
      do k=1,(nlxmax-nlxmin+1)*(nlymax-nlymin+1)
            call random_number(r1)            
            ix=int(r1*(nlxmax-nlxmin+1))+nlxmin
            call random_number(r1)            
            iy=int(r1*(nlymax-nlymin+1))+nlymin
c     choose a random site on L*L lattice
c     First do bacteria thing
            if(Bstate(ix,iy,1).ne.0.and.Bstate(ix,iy,1).le.20) then
               if(iy.eq.1.or.iy.eq.Ly) then
                  write(6,*)  iy,Ly
                  stop
               end if
c     the system is filled, no space to grow
               call random_number(r1)
               if(r1.lt.grow*dt*monod(nEmpty(ix,iy),iEtest)) then
                  if(mod(Bstate(ix,iy,1),10).ne.0) then
                     Bstate(ix,iy,1)=Bstate(ix,iy,1)+1
                  else
ccccccccccc the cell needs to divide. First, the general direction needs to be chosen.
ccccccccccc I check Nangle directions to see where is the closest empty site.
ccccccccccc That should be hte general direction of the push. 
ccccccccccc  Notice that there is at least one empty site with in radiEmpty.
                     call random_number(r1)
                     call ClosestEmptySite(Lx,Ly,Bstate,ix,iy,iix,iiy,
     &                     radiEmpty,irEmpty,r1)
                     px=abs(dble(iix-ix))
                     py=abs(dble(iiy-iy))
                     call random_number(r1)
                     if(r1.lt.px/(px+py)) then
                        jx=ix+sign(1,iix-ix)
                        jy=iy
                     else  
                        jy=iy+sign(1,iiy-iy)
                        jx=ix
                     end if
                     BstateTEMP(1)=Bstate(jx,jy,1)
                     BstateTEMP(2)=Bstate(jx,jy,2)
                     Bstate(jx,jy,1)=Bstate(ix,iy,1)-10+1
                     Bstate(ix,iy,1)=Bstate(jx,jy,1)
                     Bstate(jx,jy,2)=Bstate(ix,iy,2)
                     Bstate(ix,iy,2)=0
                     do while (BstateTEMP(1).ne.0)
                        px=abs(dble(iix-jx))
                        py=abs(dble(iiy-jy))
                        call random_number(r1)
                        if(r1.lt.px/(px+py)) then
                           jjx=jx+sign(1,iix-jx)
                           jjy=jy
                        else 
                           jjx=jx 
                           jjy=jy+sign(1,iiy-jy)
                        end if
                        BstateTEMP2(1)=Bstate(jjx,jjy,1)
                        BstateTEMP2(2)=Bstate(jjx,jjy,2)
                        Bstate(jjx,jjy,1)=BstateTEMP(1)
                        Bstate(jjx,jjy,2)=BstateTEMP(2)                        
                        BstateTEMP(1)=BstateTEMP2(1)
                        BstateTEMP(2)=BstateTEMP2(2)
                        jx=jjx
                        jy=jjy
                     end do
                     x0=jx
                     y0=jy                     
                     do jjy=max(jy-irEmpty,1),min(jy+irEmpty,Ly)
                        do jjx=max(jx-irEmpty,1),min(jx+irEmpty,Lx)
                           x=jjx
                           y=jjy
                           if(sqrt((x-x0)**2+(y-y0)**2).lt.radiEmpty)
     &                          then
                              nEmpty(jjx,jjy)=nEmpty(jjx,jjy)-1                           
                           end if
                        end do
                     end do
                     nlxmax2=max(nlxmax2,jx+10)
                     nlymax2=max(nlymax2,jy+10)
                     nlxmax2=min(nlxmax2,Lx)
                     nlymax2=min(nlymax2,Ly)
                     nlxmin2=min(nlxmin2,jx-10)
                     nlymin2=min(nlymin2,jy-10)
                     nlxmin2=max(nlxmin2,1)
                     nlymin2=max(nlymin2,1)            
                  end if
               end if
            elseif(Bstate(ix,iy,1).ge.21.and.Bstate(ix,iy,1).le.30) then
               call random_number(r1)
               if(r1.lt.decision*dt*(monod(nEmpty(ix,iy),iEtest)
     &              +epsilon))
     &              Bstate(ix,iy,1)=32
            elseif(Bstate(ix,iy,1).ge.32.and.Bstate(ix,iy,1).le.40) then
               call random_number(r1)
               if(r1.lt.burst*dt*(monod(nEmpty(ix,iy),iEtest)+epsilon))
     &              then
                  if(Bstate(ix,iy,1).ne.40) then
                     Bstate(ix,iy,1)=Bstate(ix,iy,1)+1
                  else
                     Bstate(ix,iy,1)=0
                     x0=ix
                     y0=iy                                          
                     do jy=max(iy-irEmpty,1),min(iy+irEmpty,Ly)
                        do jx=max(ix-irEmpty,1),min(ix+irEmpty,Lx)
                           x=jx
                           y=jy
                           if(sqrt((x-x0)**2+(y-y0)**2).lt.radiEmpty)
     &                          then
                              nEmpty(jx,jy)=nEmpty(jx,jy)+1
                           end if
                        end do
                     end do                     
ccccccccccphage distribution, done by Gaussian distribution
                     do j=1,nburst
                        Bstate(ix,iy,2)=Bstate(ix,iy,2)+1
                        nlxmax2=max(nlxmax2,ix+10)
                        nlymax2=max(nlymax2,iy+10)
                        nlxmax2=min(nlxmax2,Lx)
                        nlymax2=min(nlymax2,Ly)
                        nlxmin2=min(nlxmin2,ix-10)
                        nlymin2=min(nlymin2,iy-10)
                        nlxmin2=max(nlxmin2,1)
                        nlymin2=max(nlymin2,1)            
                     end do
ccccccccc phage distribution done                     
                  end if
               end if
            end if
c     now do phage staff
            if(Bstate(ix,iy,2).gt.0) then
               nphage=Bstate(ix,iy,2)
               do i=1,nphage
                  call random_number(r1)
                  if(Bstate(ix,iy,1).gt.0.and.
     &                    r1.lt.eta*dt) then
                     Bstate(ix,iy,2)=Bstate(ix,iy,2)-1
                     if(Bstate(ix,iy,1).le.10) then
                        Bstate(ix,iy,1)=Bstate(ix,iy,1)+20
                     elseif(Bstate(ix,iy,1).ge.21.and.
     &                       Bstate(ix,iy,1).le.30) then
                        Bstate(ix,iy,1)=Bstate(ix,iy,1)-10
                     end if
                  elseif(r1.lt.pdiff*dt) then
                     Bstate(ix,iy,2)=Bstate(ix,iy,2)-1
                     call random_number(r1)                     
                     call randomneighbor(Lx,Ly,ix,iy,jx,jy,r1)
                     Bstate(jx,jy,2)=Bstate(jx,jy,2)+1
                     nlxmax2=max(nlxmax2,jx+10)
                     nlymax2=max(nlymax2,jy+10)
                     nlxmax2=min(nlxmax2,Lx)
                     nlymax2=min(nlymax2,Ly)
                     nlxmin2=min(nlxmin2,jx-10)
                     nlymin2=min(nlymin2,jy-10)
                     nlxmin2=max(nlxmin2,1)
                     nlymin2=max(nlymin2,1)            
                  end if
               end do
            end if
         end do
         if(mod(it,tfinal/10).eq.1) then
            write(10+it/(tfinal/10),*) '#time=',time
            write(20+it/(tfinal/10),*) '#time=',time
            write(30+it/(tfinal/10),*) '#time=',time
            write(40+it/(tfinal/10),*) '#time=',time
            write(50+it/(tfinal/10),*) '#time=',time
            write(60+it/(tfinal/10),*) '#time=',time            
            do ix=1,Lx
               do iy=1,Ly
                  x=ix
                  y=iy
c                  write(50+it/(tfinal/10),*) x,y,Bstate(ix,iy,2)
                  if(Bstate(ix,iy,1).ge.1.and.
     &                 Bstate(ix,iy,1).le.10)  then
                     write(10+it/(tfinal/10),*)
     &                    x,y,Bstate(ix,iy,1)
                  elseif(Bstate(ix,iy,1).ge.11.and.
     &                    Bstate(ix,iy,1).le.20)  then
                     write(20+it/(tfinal/10),*)
     &                    x,y,Bstate(ix,iy,1)
                  elseif(Bstate(ix,iy,1).ge.21.and.
     &                    Bstate(ix,iy,1).le.30)  then
                     write(30+it/(tfinal/10),*)
     &                    x,y,Bstate(ix,iy,1)
                  elseif(Bstate(ix,iy,1).ge.31.and.
     &                    Bstate(ix,iy,1).le.40)  then
                     write(40+it/(tfinal/10),*)
     &                    x,y,Bstate(ix,iy,1)
                  end if
                  if(Bstate(ix,iy,2).gt.0) then
                     write(50+it/(tfinal/10),*) x,y,Bstate(ix,iy,2)
                  end if
c                  write(60+it/(tfinal/10),*)
c     &                 x,y,nEmpty(ix,iy)
c                  if(Bstate(ix,iy,1).gt.0) then
c            write(70+it/(tfinal/10),*) x,y,monod(nEmpty(ix,iy),iEtest)
c                  end if
               end do
c               write(50+it/(tfinal/10),*)
c               write(60+it/(tfinal/10),*)                
            end do
         end if
         time=time+dt
      end do
      end
cccccccccccccccccccccccccccc
      double precision function monod(nEmpty,iEtest)
      integer nEmpty, iEtest
      double precision food
      food=(dble(nEmpty)/dble(iEtest-1))
      monod=(food/0.5d0)/(1.d0+(food/0.5d0))      
c      monod=food
      return
      end
cccccccccccccccccccccccccccccccc
      subroutine randomneighbor(Lx,Ly,ix,iy,jx,jy,r1)
      implicit none
      integer ix,iy,jx,jy,Lx,Ly
      double precision r1
      if(r1.lt.0.25d0)then
         jx=ix+1
         if(jx.eq.Lx+1) jx=1
         jy=iy
      elseif(r1.lt.0.5d0)then
         jy=iy+1
         if(jy.eq.Ly+1) jy=1
         jx=ix
      elseif(r1.lt.0.75d0)then
         jx=ix-1
         if(jx.eq.0) jx=Lx
         jy=iy
      else
         jy=iy-1
         if(jy.eq.0) jy=Ly
         jx=ix
      end if
      return
      end
ccccccccccccccccccccccccccccccccccccccc
      subroutine ClosestEmptySite(Lx,Ly,Bstate,ix,iy,jx,jy,radiEmpty,
     &    irEmpty,r1)
      implicit none
      integer ix,iy,jx,jy,Lx,Ly,jjx,jjy,irEmpty
      integer Bstate(Lx,Ly,2)
      double precision radiEmpty,x,y,x0,y0,r1
      integer List(3*irEmpty,2), ntotal,nchoose
      double precision distnow,distshort

      
      distshort=radiEmpty*radiEmpty+1.d0
      ntotal=0
      List=0
c     This part of searching empy site code can be speeded up if the check starts from closest site
c     and stops when it finds empty sites. Needs to find all the empty sites in the same distance 
c     but no need to find farther away than that. 
      do jjy=max(iy-irEmpty,1),min(iy+irEmpty,Ly)
         do jjx=max(ix-irEmpty,1),min(ix+irEmpty,Lx)
            x0=ix
            y0=iy
            x=jjx
            y=jjy
c           jjx=jx
c            jjy=jy
c            if(jjx.lt.1) jjx=jjx+Lx
c            if(jjx.gt.Lx) jjx=jjx-Lx
c            if(jjy.lt.1) jjy=jjy+Ly
c            if(jjy.gt.Ly) jjy=jjy-Ly
            if(Bstate(jjx,jjy,1).eq.0) then
               distnow=((x-x0)**2+(y-y0)**2) 
               if(distnow.lt.distshort) then
                  ntotal=1
                  List(ntotal,1)=jjx
                  List(ntotal,2)=jjy
                  distshort=distnow
               elseif(distnow.eq.distshort) then
                  ntotal=ntotal+1
                  List(ntotal,1)=jjx
                  List(ntotal,2)=jjy
               end if
            end if   
         end do
      end do
      if(ntotal.eq.0) then
         write(6,*) 'no empty sites!'
         stop
      end if
      nchoose=int(ntotal*r1)+1
      jx=List(nchoose,1)
      jy=List(nchoose,2)
      return
      end
