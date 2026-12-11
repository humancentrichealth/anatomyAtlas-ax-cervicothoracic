# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native metric transition geometry, following the Wave 59 A rim and loft method."""
from math import cos, exp, hypot, pi, sin, sqrt

LEVELS=('c6','c7','t1','t2','t3','t4','t5')
HEIGHT=(49,26,0,-25,-50,-76,-103)
AP=(1,0,-2,-4,-6,-8,-10)
N=68

def bevel(v):
    return max(0,min(1,v))

def gaussian(angle,direction,width):
    return exp(-((1-cos(angle-direction))/(width*width/2)))

def bone(level):
    """Continuous toroidal bone, with separate body, arch and process relief in its rim."""
    y0,z0=HEIGHT[level],AP[level]
    meridian=((.12,.02),(.37,0),(.66,0),(.88,.025),(.97,.085),(1,.18),(1,.33),
              (1,.50),(1,.67),(1,.82),(.97,.915),(.88,.975),(.66,1),(.37,1),(.12,.98),
              (.02,.89),(0,.72),(0,.50),(0,.28),(.02,.11),(.12,.02))
    outer_ml=(17,18,19,20,21,22,22.8)[level]
    body_ap=(28,29,30,30.7,31.5,32,33)[level]
    spin=(31,38,37,38,40,41,42)[level]
    rings=[]
    for blend,depth in meridian:
        ring=[]
        for i in range(N):
            theta=2*pi*(i+.119)/N
            c,s=cos(theta),sin(theta)
            forward=max(0,s)
            back=max(0,-s)
            rin=1/hypot(c/(11.7-.29*level),s/(9.0-.17*level))
            rin*=1+.055*sin(3*theta)
            body=(1/hypot(c/outer_ml,s/body_ap)-14)*(forward**.47)
            transverse=(11 if level<2 else 15+(.15*level))*(gaussian(theta,-.28,.18)+gaussian(theta,pi+.28,.18))
            facets=4.9*(gaussian(theta,-.82,.22)+gaussian(theta,pi+.82,.22))
            tail=(spin-15)*gaussian(theta,-pi/2,.12)
            radius=rin+blend*(14.2+body+transverse+facets+tail-rin)
            x,z=c*radius,s*radius+z0
            tip=bevel((back*radius-19)/(spin-19))*exp(-(x/7)**4)
            offset=-tip*(2 if level<2 else 4+level*.45)+.05*forward
            half=((6.45+1.75*forward**.75)*(1-tip)+(2.6+(.15*level))*tip)
            half*= 1-.34*bevel((abs(x)-13)/13)*(1-forward)
            if level==0:
                offset+=blend*.95*forward*exp(-((abs(x)-13)/2.1)**2)*depth**6
            ring.append((x,y0+offset+(2*depth-1)*half,z))
        rings.append(ring)
    return rings

OUTER=((-1,.76),(-.89,.91),(-.68,.976),(-.34,1),(0,1.015),(.34,1),(.68,.976),(.89,.91),(1,.76))
INNER=((-1,.39),(-.86,.71),(-.62,.91),(-.32,.982),(0,1),(.32,.982),(.62,.91),(.86,.71),(1,.39))

def disc(level,core=False,margin=0):
    """Same parameters generate the contained nucleus and its matching annular interface."""
    y=(HEIGHT[level]+HEIGHT[level+1])/2
    z=(AP[level]+AP[level+1])/2+20.4+.1*level
    width=15.7+.52*level
    depth=8.2+.22*level
    half=2.65+.14*level
    if core:
        z-=.80
        width,depth,half=width*.58-margin,depth*.63-margin,half*.61-margin
    return [[(width*k*cos(t)*(1+.09*sin(t)),
              y+h*half+.32*k*sin(t),
              z+depth*k*(sin(t)+.10*max(0,-sin(t))**8))
             for i in range(62) for t in (2*pi*(i+.131)/62,)]
            for h,k in (INNER if core else OUTER)]

def tube(stations,sides=24):
    """Elliptical profiles in locally transported frames for posterior and costal tissues."""
    rings=[]
    for i,(x,y,z,a,b) in enumerate(stations):
        prev=stations[max(0,i-1)]
        nxt=stations[min(i+1,len(stations)-1)]
        tx,ty,tz=(nxt[j]-prev[j] for j in range(3))
        length=sqrt(tx*tx+ty*ty+tz*tz)
        tx,ty,tz=tx/length,ty/length,tz/length
        if abs(ty)<.91:
            ux,uy,uz=-tz,0,tx
        else:
            ux,uy,uz=ty,-tx,0
        l=sqrt(ux*ux+uy*uy+uz*uz)
        ux,uy,uz=ux/l,uy/l,uz/l
        vx,vy,vz=ty*uz-tz*uy,tz*ux-tx*uz,tx*uy-ty*ux
        rings.append([(x+a*ux*cos(t)+b*vx*sin(t),
                       y+a*uy*cos(t)+b*vy*sin(t),
                       z+a*uz*cos(t)+b*vz*sin(t))
                      for j in range(sides) for t in (-2*pi*(j+.173)/sides,)])
    return rings

def mirror(stations,side):
    return [(side*x,y,z,a,b) for x,y,z,a,b in stations]

def facet(level,side,core=False):
    y=(HEIGHT[level]+HEIGHT[level+1])/2
    z=(AP[level]+AP[level+1])/2
    positions=[(14.9,y-2.45,z-12.5,2,1.1),(16.9,y-1.60,z-13.2,3.7,1.95),
               (18.0,y,z-14,4.3,2.2),(19.1,y+1.5,z-14.8,3.6,1.7),
               (21.2,y+2.4,z-16,1.7,1.0)]
    if core:
        positions=[(x,y,z,a*.56,b*.52) for x,y,z,a,b in positions[1:-1]]
    return tube(mirror(positions,side))

def root(side, segment=1):
    positions=[(2.3,16.1,-3.5,.82,.64),(5.4,15.2,-3.0,1.20,.84),
               (8.7,14,-1.7,1.37,1.02),(12.0,12.9,-.2,1.8,1.26),
               (14.5,12.0,1.1,2.25,1.62),(17.5,11.2,2.6,2.18,1.49),
               (21.6,10.4,4.9,1.76,1.10),(26.8,9.1,7.8,1.60,.99),
               (32.0,8.2,11.6,1.55,.95),(36,7.2,15,1.42,.80)]
    if segment==2:
        positions=[(x,y-25.9,z-2.1,a*.92,b*.92) for x,y,z,a,b in positions]
    return tube(mirror(positions,side),34)

def nerve_window(side):
    """Matched DRG sleeve and intact nerve coordinates at the C7–T1 foraminal waist."""
    occupied=root(side)[3:8]
    inner=[]
    outer=[]
    for i, ring in enumerate(occupied):
        center=tuple(sum(p[j] for p in ring)/len(ring) for j in range(3))
        # Keep natural open ends, taper the modeled fibrous sleeve at each specimen trim.
        dilation=(1.10,1.29,1.31,1.23,1.10)[i]
        def radial(factor):
            return [tuple(c+factor*(q-c) for c,q in zip(center,p)) for p in ring]
        inner.append(radial(1.04))
        outer.append(radial(dilation))
    return [*outer,*reversed(inner),outer[0]],occupied


def first_rib(side):
    positions=[(16,-4.7,16,1.8,2.1),(19,-4.4,14,3.3,2.8),(23,-3.6,9,3.0,2.4),
               (26,-3.1,2,2.7,2.3),(32,-2.7,-4.8,3.8,3.1),(39,-3.8,-8,4.0,3.4),
               (52,-5.7,-8.1,4.15,3.6),(63,-8.3,-2.0,4.25,3.5),(71,-12.3,9.0,4.15,3.25),
               (72,-17.9,23.0,4.25,3.30),(66,-23,37,4.40,3.5),
               (56,-26.6,47,4.70,3.6),(46,-28.6,53,4.50,3.3),(39,-30,55,3.6,2.8)]
    return tube(mirror(positions,side),30)

def dome(side):
    """Suprapleural membrane segment spanning the inlet within the first rib's inner arc."""
    stations=((24.7,24.3,-7.3,1.00),(30,19.3,1.1,3.1),(35,14.9,12,3.9),(40,14.2,17,5.7),(46,12.6,20,10.7),
              (52,9,22,14),(58,4.6,23,15),(63,0.8,23,13.5),
              (66.5,-4.6,22.5,10.6),(68,-8.7,21.2,6.7),(68.6,-11.5,21,2.35))
    rings=[]
    for x,y,z,depth in stations:
        ring=[]
        for i in range(44):
            t=-2*pi*(i+.155)/44
            ring.append((side*x,y+.74*sin(t),z+depth*cos(t)))
        rings.append(ring if side>0 else ring[::-1])
    return rings


def posterior_band():
    levels=[(0,54,-28,5.6,1.04),(0,47,-30.1,5.3,1.03),
            (0,40,-32.0,5.15,1.12),(0,33,-35.2,4.9,1.15)]
    ends=[(2,38.34),(7.35,39.35),(7.8,42.65),(8.25,45.25),(8.7,48.23),(9.15,51.40)]
    for i,(drop,z) in enumerate(ends,1):
        levels.append((0,HEIGHT[i]-drop,-z,4.4 if i==1 else 2.85-.14*i,1.02))
        if i<6:
            levels.append((0,(HEIGHT[i]+HEIGHT[i+1])/2-4.0,-(z+ends[i][1])/2-.3,3.05-.12*i,1.13))
    return tube([(x,y,z-1.6,a,b) for x,y,z,a,b in levels],24)
