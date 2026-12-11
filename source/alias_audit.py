# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Localize positive signed-grid edges that actually cross the native airway wall."""
from collections import defaultdict, deque
from itertools import product
import math
from pathlib import Path

import author

def audit():
    leaf=author.primary()
    sdf=author.field_folder("whole")/(author.SLUG+".sdfb")
    origin,pitch,size,_,distance=author.field.field_lattice(sdf)
    xline,yline,zline=[tuple(o+d*j for j in range(n)) for o,d,n in zip(origin,pitch,size)]
    world=(xline,yline,zline)
    allowed=[range(len(xline)),[i for i,y in enumerate(yline) if y>-.0737],
             [i for i,z in enumerate(zline) if z<.056]]
    present={v for v in product(*allowed) if distance(v)>0}
    index=defaultdict(list)
    points,faces=author.base.decode_geometry(leaf)
    for face_id,tri in enumerate(faces):
        vertices=[points[i] for i in tri]
        projected=[range(
            max(0,math.floor((min(v[d] for v in vertices)-origin[d])/pitch[d]-1e-7)),
            min(size[d]-1,math.floor((max(v[d] for v in vertices)-origin[d])/pitch[d]+1e-7))+1)
            for d in range(3)]
        for cell in product(*projected):
            index[cell].append(face_id)
    forward=[v for v in product((0,1),repeat=3) if any(v)]
    steps=forward+[tuple(-d for d in e) for e in forward]
    blocked={}
    def point(cell):
        return tuple(v[j] for v,j in zip(world,cell))
    for start,faces_here in index.items():
        if start not in present:
            continue
        start_m=point(start)
        for edge in forward:
            end=tuple(i+j for i,j in zip(start,edge))
            if end not in present:
                continue
            end_m=point(end)
            direction=author.base.sub(end_m,start_m)
            contacts=[]
            for k in faces_here:
                a,b,c=(points[i] for i in faces[k])
                e1,e2=author.base.sub(b,a),author.base.sub(c,a)
                p=author.base.cross(direction,e2)
                det=author.base.dot(e1,p)
                if abs(det)<1e-16:
                    continue
                off=author.base.sub(start_m,a)
                u=author.base.dot(off,p)/det
                if not 0<=u<=1:
                    continue
                q=author.base.cross(off,e1)
                v=author.base.dot(direction,q)/det
                t=author.base.dot(e2,q)/det
                if 0<=v and u+v<=1 and 1e-8<t<1-1e-8:
                    contacts.append([1000*(o+d*t) for o,d in zip(start_m,direction)])
            if contacts:
                blocked[start,end]=contacts
    def get_component(seeds, permitted=lambda _a,_b:True):
        found=set(seeds)
        pending=deque(seeds)
        while pending:
            p=pending.popleft()
            for e in steps:
                q=tuple(a+b for a,b in zip(p,e))
                if q not in found and q in present and tuple(sorted((p,q))) not in blocked and permitted(p,q):
                    found.add(q)
                    pending.append(q)
        return found
    center=tuple(min(range(len(axis)),key=lambda i:abs(axis[i]-goal)) for axis,goal in zip(world,(0,-.023,0)))
    internal=get_component([center])
    surface=[q for q in present if any(i in (0,n-1) for i,n in zip(q,size))]
    ambient=get_component(surface)
    groups=defaultdict(list)
    candidates=[]
    for (a,b),contact in blocked.items():
        x,y,z=contact[0]
        location=("posterior-pharyngeal-bend" if .0<y<40 and z<-11 else
                  "laryngeal" if -27<y<28 else "cervical-trachea" if y<=-27 else "nasal-nasopharyngeal")
        direct=(a in internal and b in ambient) or (b in internal and a in ambient)
        if a in internal or b in internal or direct:
            groups[location].append(dict(first=point(a),last=point(b),crossingsMm=contact,internalToAmbient=direct))
        if direct:
            candidates.append(dict(region=location,first=point(a),last=point(b),crossingsMm=contact))
    compact={
        "uncrossedAirwayNodeCount":len(internal),
        "uncrossedExteriorNodeCount":len(ambient),
        "airwayReachedExteriorWithoutCrossing":bool(internal&ambient),
        "nativeGridDimensions":size,
        "positiveEdgesIntersectingMesh":len(blocked),
        "directNativeGridAliasBridges":candidates,
        "clusters":{},
        "source":author.spec(leaf),
        "field":author.spec(sdf),
        "interpretation":"Positive nodes may straddle two boundaries of thin tissue. Direct triangle intersections disqualify those native interpolation edges as physiological paths.",
    }
    for region,rows in groups.items():
        coords=[c for row in rows for c in row["crossingsMm"]]
        compact["clusters"][region]=dict(gridEdgeCount=len(rows),
            boundsMm=[[min(p[i] for p in coords) for i in range(3)],[max(p[i] for p in coords) for i in range(3)]],
            internalToAmbientEdgeCount=sum(row["internalToAmbient"] for row in rows))
    c=author.field.cut_contours(author.field.mesh_surface(leaf),[0,1,0,.0018])
    ring=max((q for q in c["loops"] if q["nestingDepth"]==1),key=lambda q:q["areaMm2"])
    polygon=[tuple(1000*v for v in q) for q in ring["sectionCoordinates"]]
    def permitted(a,b):
        xa,ya,za=point(a)
        xb,yb,zb=point(b)
        if (ya<-.0018)==(yb<-.0018):
            return True
        lerp=(-.0018-ya)/(yb-ya)
        x,z=1000*(xa+lerp*(xb-xa)),1000*(za+lerp*(zb-za))
        inside=False
        for (u,v),(s,w) in author.field.closed_edges(polygon):
            if (v>z)!=(w>z):
                inside^=x<(s-u)*(z-v)/(w-v)+u
        if inside:
            return False
        return min(author.field.segment_distance(l,r,(x,z)) for l,r in author.field.closed_edges(polygon))>1.1
    nominates={"vestibule":(0,.017,-.005),"nasopharynx":(0,.045,-.025),"rima":(0,-.0018,.003),
               "left-naris":(.004,.037,.054),"right-naris":(-.004,.037,.054),"cervical":(0,-.067,0)}
    cells={name:tuple(min(range(len(axis)),key=lambda i:abs(axis[i]-goal)) for axis,goal in zip(world,nominal))
           for name,nominal in nominates.items()}
    basin=get_component([cells["vestibule"]],permitted)
    assert all(v in internal for v in cells.values()) and center not in basin
    compact["meshVetoedRimaGate"]={
        "physiologicalPortsMasked":True,"rimaYmm":-1.8,"exactRimaOpeningMm2":ring["areaMm2"],"projectionToleranceMm":1.1,
        "infraglotticReachAfterRimaGate":center in basin,"upstreamPositiveNodes":len(basin),
        "allSixWitnessesInUngatedPhysicalAirway":True,
        "scope":"Actual basic SDFB positive-grid edges inside the native 10D wall. Edges crossing any physical wall triangle are vetoed before testing the exact glottic aperture."}
    output=author.evidence_root()/"physical-alias-audit.json"
    author.base.save(output,compact)
    print(compact["clusters"], "direct",len(candidates), "physical escape",bool(internal&ambient),flush=True)
    return compact

if __name__=="__main__":
    audit()

