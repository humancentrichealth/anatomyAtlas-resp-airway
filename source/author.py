# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Metric nasal-to-tracheal anatomy with native signed surfaces and sections."""
from array import array
from bisect import bisect_right
import importlib.util
import json
import math
import os
from pathlib import Path
import struct
import sys

HERE=Path(__file__).resolve().parent
PROD=HERE.parent.parent
def load(tag,path):
    spec=importlib.util.spec_from_file_location(tag,path)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module
base=load("w68_native", PROD/"anatomy-wave68/rt-actions-vibescript-r2/author.py")
field=load("w67_native", PROD/"anatomy-wave67/found-field-topology-r2/author.py")
base.HERE=HERE
ASSET="urn:qualia:anatomy:medical-atlas:respiratory:adult-reference:adult-nasal-cavity-nasopharynx-larynx-glottis-and-cervical-tracheal-airway-skl2:r2"
SLUG=ASSET.split(":")[-2]
JOB="RESP-AIRWAY"
PRODUCER="w70-p1-resp-conducting-airway"
NOTICE=base.NOTICE
WALL=ASSET+"#conducting-airway-tissue"
CAVITIES={
    "upper":ASSET+"#supraglottic-laryngeal-vestibule-lumen",
    "lower":ASSET+"#infraglottic-cervical-tracheal-lumen",
}
RUN=os.environ.get("W70_AIRWAY_ATTEMPT","attempt-h-thin")
MESHES=[("whole",64,(-39,-84,-54),(39,77,67)),
        ("upper",68,(-30,-5,-41),(30,38,40)),
        ("lower",68,(-29,-81,-23),(29,4,25))]
# Station at Y, airway centre Z, left/right and anterior/posterior luminal radii,
# and left/right and anterior/posterior radii of the outer mucocartilaginous wall.
THROAT=[
    (-95,0,8.4,8.0,10.7,10.2),(-72,0,8.7,8,11.4,10.5),
    (-42,-.8,9.0,8.2,12,10.7),(-29,-.5,9.7,8.9,13.7,12),
    (-23,0,11.0,9.5,16.2,13.2),(-15,0.6,9.7,8.6,15.4,13.4),
    (-8,0.9,7.3,7.4,16.2,13.2),(-2,1.4,5.3,7.4,19.0,14.2),
    (3.5,1.2,7.9,8.1,20.5,15.1),(7.5,-.25,12.8,8.3,22,15),
    (12.3,-1.7,8.9,8.4,22,15.2),(16,-3,9.9,9.2,22.5,16.4),
    (22,-6.5,12.5,11.8,20.3,16.7),(29,-14,14.0,13.9,18,17.6),
    (36,-23,15.5,12.9,20,17),(48,-25,15.6,12.4,19.8,17.4),
    (59,-24,14.7,10.5,18.5,14.7),(68,-22,11,7,14.5,10),
]
# Nasal stations in Z. Chamber heights and widths stop at the posterior arch.
NOSE=[
    (-30,49,7.5,8,12,12),(-23,49,10,10.8,17,14),
    (-17,49,12,12.8,18,16),(-8,49,13.8,15.4,19.5,19),
    (12,48,13.7,17.5,20,21.8),(30,47,12.2,16.5,18.8,20.0),
    (42,44,10.0,12.7,16.0,17.5),(50,39,7.3,7.1,12.4,11.8),
    (58,36.3,5.2,4.5,10.7,7.2),(67,36,4.7,4.3,10.4,7.0),
]
TRACHEAL_RINGS=(-70,-64,-58,-52,-46,-40,-34)
def blend(a,b,k):
    overlap=max(k-abs(a-b),0)
    return min(a,b)-overlap*overlap/(4*k)
def gauss(t):
    return math.exp(-t*t)
def profile(table, station):
    i=max(1,min(len(table)-1,bisect_right([r[0] for r in table],station)))
    a,b=table[i-1],table[i]
    t=max(0.,min(1.,(station-a[0])/(b[0]-a[0])))
    # Smooth each interval without exceeding anatomical station bounds.
    t=t*t*(3-2*t)
    return tuple(v+(w-v)*t for v,w in zip(a[1:],b[1:]))
def ellipse(a,b,x,z):
    return (math.hypot(x/a,z/b)-1)*min(a,b)

def yz_data(y,z,scope):
    cl,a,b,ao,bo=profile(THROAT,y)
    trim_low={"whole":-75.7,"upper":.65,"lower":-75.7}[scope]
    trim_high={"whole":63.4,"upper":28.5,"lower":-3.1}[scope]
    stop=max(trim_low-y,y-trim_high)
    ring=sum(1.02*gauss((y-h)/1.40) for h in TRACHEAL_RINGS)
    rings=max(0.,min(1.,(z-cl+7.2)/3.6))*ring
    cricoid=gauss((y+25)/4.4)*(1.5+1.7*max(0.,min(1.,(cl-z)/10)))
    thyroid=2.45*gauss((y-7)/11)*gauss((z-12)/8.0)
    # True folds narrow the anterior rima; the vestibular folds are superior to ventricles.
    glottis=gauss((y+1.8)/2.1)
    vestibular=gauss((y-12.4)/2.2)
    lateral_recess=gauss((y-6.8)/2.7)*gauss((z-1.4)/6.5)
    # Two posterior arytenoid mounds at the posterior ends of the glottic margins.
    ary=4.0*gauss((y-1.5)/4.3)*gauss((z+5.2)/2.5)
    # Epiglottic contour occupies anterior vestibular wall, with free upper leaf behind its outer support.
    epi=4.0*gauss((y-22.5)/6.8)*gauss((z-4.5)/3.7)
    dz=z-cl
    outer_y=stop
    a_eff=a+2.0*lateral_recess-(.7+1.4*max(0,min(1,(dz+5)/12)))*glottis-.7*vestibular
    nasal=profile(NOSE,z) if scope=="whole" else None
    return dz,a_eff,b,ao+rings+cricoid*.6,bo+rings+cricoid+thyroid,outer_y,ary,epi,nasal

def distances(x,y,z,data):
    dz,a,b,ao,bo,stop,ary,epi,nasal=data
    xx=abs(x)
    # Inner field is a continuous respiratory lumen, with local folds and relief.
    throat_outer=max(stop,ellipse(ao,bo,xx,dz))
    aperture=ellipse(a,b,xx,dz)
    ary_shape=(math.hypot((xx-5.3)/2.8,(y-1.5)/5,(z+5.2)/4)-1)*2.8
    epi_shape=(math.hypot(xx/7.5,(y-23.0)/10,(z-3.5)/4.4)-1)*4.4
    if ary>.012:
        aperture=max(aperture,-ary_shape)
    if epi>.012:
        aperture=max(aperture,-epi_shape)
    throat_inner=max(aperture,y-60.8) if RUN!="attempt-a" and nasal is not None else aperture
    if nasal is None:
        return throat_outer,throat_inner
    cy,ra,rb,oa,ob=nasal
    ny=y-cy
    nose_outer=max(-27-z,z-57.4,ellipse(oa,ob,xx,ny))
    taper=max(0.,min(1.,(z+28.)/10))
    medial=1.6 if RUN in ("attempt-f","attempt-g") else 1.35*taper
    half=.53*ra
    nose_inner=max(-28.6-z,medial-xx,ellipse(half,rb,xx-(half+.57*medial),ny))
    ridge_strength=max(0.,min(1.,(z+14)/11,(47-z)/12))
    for level,radius,reach in [(-8.1,2.45,4.75),(-.8,2.00,4.12),(7.1,1.52,3.35)]:
        start=ra-reach*ridge_strength
        fold=(math.hypot((xx-(ra+.8))/max(1.,ra+.8-start),(ny-level-.035*(xx-ra))/radius)-1)*radius
        nose_inner=max(nose_inner,-fold)
    # Min union includes only the conducting lumen; the posterior atrium joins the two choanae.
    return blend(throat_outer,nose_outer,3.5),blend(throat_inner,nose_inner,2.2)

def dense_sample(scope,n,lo,hi):
    folder=HERE/RUN/"analytic"
    folder.mkdir(parents=True,exist_ok=True)
    path=folder/(scope+".sdf")
    if path.exists():
        return path
    spacing=[(b-a)/(n-1) for a,b in zip(lo,hi)]
    values=array("f")
    coords=[[a+(i+.0007)*q for i in range(n)] for a,q in zip(lo,spacing)]
    for z in coords[2]:
        for y in coords[1]:
            params=yz_data(y,z,scope)
            for x in coords[0]:
                if abs(x)>25 and RUN!="attempt-a":
                    values.append(.001*(abs(x)-24))
                else:
                    exterior,lumen=distances(x,y,z,params)
                    if RUN in ("attempt-e","attempt-f","attempt-g"):
                        clip={"whole":max(-75.7-y,z-57.4),"upper":max(.65-y,y-28.5),"lower":max(-75.7-y,y+3.1)}[scope]
                        support=4.1 if RUN=="attempt-g" and scope=="whole" else 2.5
                        exterior=max(clip,min(exterior,lumen-support))
                    values.append(.001*max(exterior,-lumen))
    stem=struct.pack("<8sI6f",b"Q42SDF16",n,*(.001*(v+.0007*d) for v,d in zip(lo,spacing)),*(.001*d for d in spacing))
    with path.open("xb") as stream:
        stream.write(stem)
        values.tofile(stream)
    return path

def geometry():
    folder=HERE/RUN/"geometry"
    blocks=[NOTICE.replace("# ","// "),'requires [capability("capability.invoke")];']
    members={}
    bindings=[]
    for scope,n,lo,hi in MESHES:
        inp=dense_sample(scope,n,lo,hi)
        bindings.append((scope,"sdf",inp))
        blocks.append(base.invoke(scope,"manifold.sdf_brick_to_mesh",f'{{sdf:"{scope}",iso_level:0.00000031}}'))
        blocks.append(base.invoke(scope+"_leaf","manifold.compile_10d",f'{{mesh:{scope},entity_iri:"{ASSET}#{scope}-native-source"}}'))
        members[scope+".10d"]=scope+"_leaf"
    base.execute_vibe(folder,base.source(blocks,members),"geometry.hmc",bindings)
    print(folder,flush=True)

if __name__=="__main__" and sys.argv[1:] == ["geometry"]:
    geometry()


CORNERS=((0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1))
CUBE_EDGES=((0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7))
def extract_surface(path, output):
    if output.exists():
        return
    with path.open("rb") as source:
        magic,n,*frame=struct.unpack("<8sI6f",source.read(36))
        assert magic==b"Q42SDF16"
        values=array("f")
        values.fromfile(source,n**3)
    origin,h=frame[:3],frame[3:]
    deltas=[x+n*y+n*n*z for x,y,z in CORNERS]
    signs=bytes(val<.00000031 for val in values)
    active={}
    points=[]
    for z in range(n-1):
        for y in range(n-1):
            for x in range(n-1):
                i=x+n*y+n*n*z
                mask=[signs[i+d] for d in deltas]
                if not any(mask) or all(mask):
                    continue
                samples=[values[i+d] for d in deltas]
                p=[0.,0.,0.]
                count=0
                for j,k in CUBE_EDGES:
                    if mask[j]==mask[k]:
                        continue
                    t=(.00000031-samples[j])/(samples[k]-samples[j])
                    for axis in range(3):
                        start=CORNERS[j][axis]
                        p[axis]+=start+(CORNERS[k][axis]-start)*t
                    count+=1
                active[i]=len(points)+1
                points.append(tuple(o+d*(w+s/count) for w,s,o,d in zip((x,y,z),p,origin,h)))
    faces=[]
    axes=(1,n,n*n)
    for i in active:
        for axis, step in enumerate(axes):
            if signs[i]==signs[i+step]:
                continue
            b,c=(axes[(axis+1)%3],axes[(axis+2)%3])
            quad=[active[j] for j in (i,i-b,i-b-c,i-c)]
            if not signs[i]:
                quad.reverse()
            a,b,c,d=quad
            faces.extend([(a,b,c),(a,c,d)])
    with output.open("x",encoding="utf-8",newline="\n") as out:
        out.write(NOTICE)
        for p in points:
            out.write("v "+" ".join(f"{v:.10g}" for v in p)+"\n")
        for t in faces:
            out.write("f "+" ".join(map(str,t))+"\n")
    print(output,len(points),len(faces),flush=True)

def convert_surfaces(only=None):
    for scope,n,lo,hi in MESHES:
        if only and scope!=only:
            continue
        inp=dense_sample(scope,n,lo,hi)
        obj=inp.with_suffix(".obj")
        extract_tetra(inp,obj)
        out=HERE/RUN/("source-"+scope)
        if out.exists():
            continue
        attr=base.COPYRIGHT+"; original analytic teaching surface; "+base.LICENSE_URI
        base.native(["convert-3d","--source",obj,"--out",out,"--license","CC-BY-NC-ND-4.0",
                     "--uri",ASSET+"#"+scope+"-source-geometry","--creator","Timothy Charles Holborn",
                     "--attribution",attr],
                    inp.parent/(scope+"-conversion.log"))





JOINTS=[
    (ASSET,None,(0,-.023,0),0.0),
    (CAVITIES["upper"],0,(0,.019,-.004),0.0),
    (CAVITIES["lower"],0,(0,-.037,0),0.0),
    (ASSET+"#left-cricoarytenoid-joint",0,(.007,.001,-.007),.21),
    (ASSET+"#right-cricoarytenoid-joint",0,(-.007,.001,-.007),.21),
    (ASSET+"#left-true-vocal-fold",3,(.0036,-.001,.003),.19),
    (ASSET+"#right-true-vocal-fold",4,(-.0036,-.001,.003),.19),
    (ASSET+"#epiglottic-hinge",0,(0,.015,.006),.34),
    (ASSET+"#cricoid-cartilage",0,(0,-.025,0),0.0),
]
def joint_code(rows):
    records=[]
    for iri,parent,p,limit in rows:
        link=f"parent:{parent}," if parent is not None else ""
        bounds=json.dumps([limit,limit,-limit,limit])
        records.append(f'{{iri:"{iri}",{link}swing_twist_rad:{bounds},bone_length_m:0.012,epistemic_tier:6,observation_method:0,confidence_q8:170}}')
    return "["+",".join(records)+"]"

def spec(path):
    return base.pin(path)
def native_source(scope):
    local=HERE/RUN/("source-"+scope)/(scope+"-archetype.10d")
    if not local.exists() and scope!="whole":
        local=HERE/"attempt-b"/("source-"+scope)/(scope+"-archetype.10d")
    return local

def fields(scope):
    original=native_source(scope)
    fast=os.environ.get("W70_FAST_NATIVE")=="yes"
    posterior=scope=="whole" and RUN=="attempt-h-thin" and os.environ.get("W70_REFINE")=="posterior"
    folder=HERE/RUN/("native-fields-g" if posterior else ("native-fields-optimized" if fast else ("native-fields-e" if scope=="whole" else "native-fields-d")))/scope
    rows=[NOTICE.replace("# ","// "), 'requires [capability("capability.invoke")];']
    ring1=[[-.002,0,-.002],[.002,0,-.002],[.002,0,.002],[-.002,0,.002]]
    ring2=[[x,.005,z] for x,_,z in ring1]
    rows.append(base.loft("anchor_mesh",[ring1,ring2],caps=True,samples=2))
    rows.append(base.invoke("anchor_asset","manifold.compile_10d",f'{{mesh:anchor_mesh,entity_iri:"{ASSET}#authoring-anchor"}}'))
    old=ASSET+"#"+scope+"-source-geometry"
    rows.append(base.invoke("reader","kinetics.compile_skl2_rig",f'{{source:anchor_asset,joints:{joint_code([(old,None,(0,0,0),0)])}}}'))
    rows.append(base.invoke("read_mesh","kinetics.bind_skin_and_morphs",f'''{{source:"retained-surface",rig:reader.rig,
      binds:[{{iri:"{old}",world_position_m:[0,0,0],world_rotor_wxyz:[1,0,0,0]}}],
      actor_group_iri:"{old}",context_iri:"{ASSET}",method:"envelope",falloff_m:0.1}}'''))
    iri=ASSET if scope=="whole" else ASSET+"#same-frame-"+scope+"-section-source"
    cavity=CAVITIES["lower" if scope=="lower" else "upper"]
    resolution=56 if scope=="whole" else 48
    mesh_handle="read_mesh.mesh"
    if fast:
        rows.append(base.invoke("thinned","manifold.simplify",f'{{mesh:read_mesh.mesh,mode:"optimize",target_triangles:{22000 if scope=="whole" else 13000}}}'))
        mesh_handle="thinned"
    refinement=""
    if scope=="whole" and not fast and os.environ.get("W70_REFINE","yes")=="yes":
        refinement=',refinement_bounds:[[-0.018,-0.009,-0.029],[0.018,0.066,0.055]]'
    if posterior:
        refinement=',refinement_bounds:[[-0.012,0.020,-0.030],[-0.003,0.029,-0.019]]'
    rows.append(base.invoke("sealed","manifold.seal_sdf_brick_10d",f'''{{mesh:{mesh_handle},
      entity_iri:"{iri}",wall_iri:"{WALL}",lumen_iri:"{cavity}",resolution:{resolution},padding:0.003,
      narrow_band_voxels:4.0{refinement}}}'''))
    outputs={scope+"-field-source.10d":"sealed.asset",scope+".sdfb":"sealed.field"}
    if scope=="whole":
        rows.append(base.invoke("rigged","kinetics.compile_skl2_rig",f'{{source:sealed.asset,joints:{joint_code(JOINTS)}}}'))
        outputs.update({SLUG+".10d":"rigged.container_10d",SLUG+".sdfb":"sealed.field"})
    base.execute_vibe(folder,base.source(rows,outputs),"fields.hmc",[("retained-surface","10d",original)])

if __name__=="__main__" and sys.argv[1:2]==["field"]:
    fields(sys.argv[2])




def extract_tetra(path,output):
    if output.exists():
        return
    with path.open("rb") as source:
        magic,n,*frame=struct.unpack("<8sI6f",source.read(36))
        assert magic==b"Q42SDF16"
        values=array("f")
        values.fromfile(source,n**3)
    iso=.00000031
    inside=bytes(x<iso for x in values)
    origin,h=frame[:3],frame[3:]
    offsets=[x+n*y+n*n*z for x,y,z in CORNERS]
    vertex=[]
    crossings={}
    faces=[]
    for z in range(n-1):
        for y in range(n-1):
            for x in range(n-1):
                root=x+n*y+n*n*z
                positions=[root+i for i in offsets]
                mask=[inside[i] for i in positions]
                if not any(mask) or all(mask):
                    continue
                def crosspoint(a,b):
                    i,j=positions[a],positions[b]
                    key=min(i,j),max(i,j)
                    old=crossings.get(key)
                    if old is not None:
                        return old
                    pa,pb=CORNERS[a],CORNERS[b]
                    t=max(.012,min(.988,(iso-values[i])/(values[j]-values[i])))
                    p=tuple(o+d*(w+p0+(p1-p0)*t) for w,p0,p1,o,d in zip((x,y,z),pa,pb,origin,h))
                    index=len(vertex)
                    vertex.append(p)
                    crossings[key]=index
                    return index
                for tet in field.TETS:
                    yes=[v for v in tet if mask[v]]
                    no=[v for v in tet if not mask[v]]
                    if not yes or not no:
                        continue
                    if len(yes)==1:
                        tris=[tuple(crosspoint(yes[0],j) for j in no)]
                    elif len(no)==1:
                        tris=[tuple(crosspoint(j,no[0]) for j in yes)]
                    else:
                        a,b,c,d=(crosspoint(i,j) for i in yes for j in no)
                        tris=[(a,b,d),(a,d,c)]
                    p=CORNERS[no[0]]
                    witness=tuple(o+d*(w+k) for w,k,o,d in zip((x,y,z),p,origin,h))
                    for a,b,c in tris:
                        pa,pb,pc=vertex[a],vertex[b],vertex[c]
                        orient=base.dot(base.cross(base.sub(pb,pa),base.sub(pc,pa)),base.sub(witness,pa))
                        faces.append((a,b,c) if orient>0 else (a,c,b))
    from collections import Counter,defaultdict
    edges=Counter(tuple(sorted((a,b))) for tri in faces for a,b in zip(tri,tri[1:]+tri[:1]))
    assert set(edges.values())=={2},Counter(edges.values())
    adjacency=defaultdict(set)
    for a,b in edges:
        adjacency[a].add(b)
        adjacency[b].add(a)
    left=set(adjacency)
    components=[]
    while left:
        first=left.pop()
        seen={first}
        queue=[first]
        while queue:
            fresh=adjacency[queue.pop()]&left
            left-=fresh
            seen|=fresh
            queue.extend(fresh)
        components.append(seen)
    sizes=sorted(map(len,components),reverse=True)
    assert sizes[0]>5000 and all(v<180 for v in sizes[1:]),sizes
    keep=max(components,key=len)
    remap={i:j for j,i in enumerate(sorted(keep),1)}
    base.save(output.with_suffix(".topology.json"),{"tetrahedralMeshVertexCounts":sizes,
         "meshComponentPolicy":"Retained connected conducting airway tissue. Any tiny disconnected field artefact is omitted.",
         "retainedVertexCount":len(keep), "signedIsoM":iso})
    with output.open("x",encoding="utf-8",newline="\n") as out:
        out.write(NOTICE)
        for i in sorted(keep):
            out.write("v "+" ".join(f"{v:.11g}" for v in vertex[i])+"\n")
        for t in faces:
            if t[0] in keep:
                out.write("f "+" ".join(str(remap[i]) for i in t)+"\n")
    print(output,sizes,flush=True)

if __name__=="__main__" and sys.argv[1:2]==["convert"]:
    convert_surfaces(sys.argv[2] if len(sys.argv)>2 else None)


REFERENCE_CUTS={
    "midsagittal-nasopharynx-larynx":("whole",(1,0,0,0)),
    "coronal-glottic-ventricle":("upper",(0,0,1,-.002)),
    "axial-cricoid-trachea":("lower",(0,1,0,.0228)),


}
def cut_candidates():
    result=dict(REFERENCE_CUTS)
    final=RUN in ("attempt-thin-b","attempt-h-thin")
    for angle in ((56,63) if final else (28,35,42,49,56,63,70,77,84)):
        s,c=math.sin(math.radians(angle)),math.cos(math.radians(angle))
        for center in ((6.8,) if final else (5.3,6.8,8.3)):
            result[f"coronal-ventricle-companion-oblique-{angle}deg-y{str(center).replace('.','p')}"]=(
                "upper",(0,s,c,-.001*(s*center+c*1.4)))
    for angle in ((57,66) if final else (57,66,75,84)):
        s,c=math.sin(math.radians(angle)),math.cos(math.radians(angle))
        result[f"midsagittal-vestibule-companion-oblique-{angle}deg"]=("upper",(c,s,0,-.0185*s))
    return result

def evidence_root():
    return HERE/RUN/"refined-evidence" if os.environ.get("W70_REFINE")=="posterior" else HERE/RUN

def field_folder(scope):
    if scope!="whole":
        return HERE/"local-profile-fields"/scope/"export"
    stage="native-fields-g" if RUN=="attempt-h-thin" and os.environ.get("W70_REFINE")=="posterior" else "native-fields-e"
    return HERE/RUN/stage/scope/"export"
def field_source(scope):
    return field_folder(scope)/(scope+"-field-source.10d")

def cut_directory():
    return HERE/RUN/("cut-candidates-refined-v2" if os.environ.get("W70_REFINE")=="posterior" else "cut-candidates-basic-v2")

def cut_source(scope):
    if scope=="whole":
        return HERE/RUN/"native-fields-e/whole/export/whole-field-source.10d"
    return field_source(scope)

def cuts():
    complete=field_source("whole").is_file()
    folder=cut_directory() if complete else HERE/RUN/"cut-local-trial"
    rows=[NOTICE.replace("# ","// "),'requires [capability("capability.invoke")];']
    outputs={}
    for i,(key,(scope,plane)) in enumerate(cut_candidates().items()):
        if not complete and scope=="whole":
            continue
        variable=f"cut_{i}"
        rows.append(base.invoke(variable,"manifold.configure_interactive_cutaway",
                                f'{{source:"{scope}",plane_abcd:{json.dumps(plane)}}}'))
        outputs[f"sections/{key}.json"]=variable+".descriptor"
    base.execute_vibe(folder,base.source(rows,outputs),"cuts.hmc",
                      [(scope,"10d",cut_source(scope)) for scope in (("whole","upper","lower") if complete else ("upper","lower"))])
    for name,(scope,plane) in cut_candidates().items():
        if not complete and scope=="whole":
            continue
        value=json.loads((folder/"export/sections"/(name+".json")).read_bytes())
        print(name,value["cut_wall_triangles"],value["lumen_triangles"],flush=True)

FMA={
    "nasal-cavity":(54378,"Nasal cavity"),"nasopharynx":(54878,"Nasopharynx"),
    "left-choana":(302410,"Left definitive choana"),"right-choana":(302408,"Right definitive choana"),
    "superior-meatus":(53138,"Superior nasal meatus"),"middle-meatus":(53139,"Middle nasal meatus"),
    "inferior-meatus":(53140,"Inferior nasal meatus"),"larynx":(55097,"Larynx"),
    "thyroid-cartilage":(55099,"Thyroid cartilage"),"cricoid-cartilage":(9615,"Cricoid cartilage"),
    "arytenoid-cartilage":(55109,"Arytenoid cartilage"),"epiglottic-hinge":(55130,"Epiglottis"),
    "left-true-vocal-fold":(55459,"Left vocal fold"),"right-true-vocal-fold":(55458,"Right vocal fold"),
    "laryngeal-ventricle":(64171,"Laryngeal ventricle"),"rima-glottidis":(55472,"Rima glottidis"),
    "supraglottic-laryngeal-vestibule-lumen":(55406,"Laryngeal vestibule"),
    "infraglottic-cervical-tracheal-lumen":(55477,"Infraglottic part of larynx"),
    "cervical-trachea":(7462,"Cervical segment of trachea"),
}
UBERON={
    "nasal-cavity":("0001707","nasal cavity"),"nasopharynx":("0001728","nasopharynx"),
    "superior-meatus":("0007163","superior nasal meatus"),"middle-meatus":("0015219","middle nasal meatus"),
    "inferior-meatus":("0015220","inferior nasal meatus"),"larynx":("0001737","larynx"),
    "thyroid-cartilage":("0001738","thyroid cartilage"),"cricoid-cartilage":("0002375","cricoid cartilage"),
    "arytenoid-cartilage":("0001740","arytenoid cartilage"),"epiglottic-hinge":("0000388","epiglottis"),
    "laryngeal-ventricle":("0035453","laryngeal ventricle"),"cervical-trachea":("0003126","trachea"),
}
NS="https://schema.qualiadb.org/medical-atlas#"
SOURCES=[
 "https://pubmed.ncbi.nlm.nih.gov/32553890/",
 "https://pubmed.ncbi.nlm.nih.gov/10562688/",
 "https://pubmed.ncbi.nlm.nih.gov/7717472/",
 "https://pubmed.ncbi.nlm.nih.gov/2068927/",
 "https://pubmed.ncbi.nlm.nih.gov/29338790/",
 "https://pubmed.ncbi.nlm.nih.gov/20379468/",
]
SCOPE="Detached adult upper conducting-airway teaching model from paired nasal airspaces and choanae through nasopharynx, laryngeal vestibule, glottis and cervical trachea. Regional lumen addresses communicate physiologically through the true glottic opening."
OPEN_SCOPE="Paranasal sinuses, middle ear, oral route and oesophageal inlet, full laryngopharyngeal and cartilage histology, distal trachea and bronchial arborisation, donor registration, clinical review and visitor runtime validation remain open."
if os.environ.get("W70_SCOPED")=="posterior-sampling":
    OPEN_SCOPE += (" The positive basic whole 56³ interpolation can step through posterior pharyngeal tissue. "
                   "Full physical wall geometry is closed at that bend. Whole-field airway containment remains unverified. "
                   "Interactive lumen picks use the separately verified 48³ local sections.")

def source_terms():
    root=HERE/"ontology-readback"
    root.mkdir(exist_ok=True)
    selected=[]
    for vocabulary,table,path,stem in [
        ("FMA",FMA,Path("C:/github/ontology/biomedical/FMA/fma.q42"),"http://purl.org/sig/ont/fma/fma"),
        ("UBERON",UBERON,Path("C:/github/ontology/biomedical/uberon/uberon.q42"),"http://purl.obolibrary.org/obo/UBERON_"),
    ]:
        for region,(id_,label) in table.items():
            iri=stem+str(id_)
            rows=base.sparql(path, f"SELECT ?label WHERE {{ <{iri}> <http://www.w3.org/2000/01/rdf-schema#label> ?label . }}",root/f"{vocabulary}-{region}.json")
            assert any(label.casefold() in str(v).casefold() for r in rows for v in r.values()),(region,rows,label)
            selected.append(dict(region=region,iri=iri,label=label,vocabulary=vocabulary))
    base.save(root/"confirmed-identities.json",{"confirmed":selected})
    return selected

if __name__=="__main__" and sys.argv[1:2]==["cuts"]:
    cuts()
if __name__=="__main__" and sys.argv[1:2]==["terms"]:
    source_terms()




MORPHS=["adduct-left-vocal-fold","adduct-right-vocal-fold","epiglottic-inlet-tilt"]
def primary():
    return field_folder("whole")/(SLUG+".10d")

def surfaces_for_motion(coords):
    result=[]
    targets=[[],[],[]]
    for i,(x,y,z) in enumerate(coords):
        for side,slot in ((1,0),(-1,1)):
            if 0.0018<side*x<0.0063 and -.005<y<.001 and -.0015<z<.010:
                t=gauss((y+.0018)/.0021)*gauss((z-.0035)/.0040)*gauss((side*x-.0037)/.002)
                if t>.1:
                    targets[slot].append((i,(-side*.00138*t,0,0)))
        if abs(x)<.009 and .015<y<.031 and -.001<z<.007:
            t=gauss(x/.007)*gauss((z-.0035)/.0039)*min(1,max(0,(y-.015)/.010))
            if t>.1:
                p=[x,y-.015,z-.006]
                angle=-.22*t
                dy=p[1]*(math.cos(angle)-1)-p[2]*math.sin(angle)
                dz=p[1]*math.sin(angle)+p[2]*(math.cos(angle)-1)
                targets[2].append((i,(0,dy,dz)))
    for key,rows in zip(MORPHS,targets):
        assert len(rows)>5,(key,len(rows))
        deltas=",".join(f'{{vertex:{i},position_m:{json.dumps([round(v,9) for v in d])}}}' for i,d in rows)
        result.append(f'{{iri:"{ASSET}#{key}",deltas:[{deltas}]}}')
    return "["+",".join(result)+"]"

def motion_native():
    source_leaf=native_source("whole")
    folder=HERE/RUN/"motion-native-source-trial"
    rows=[NOTICE.replace("# ","// "), 'requires [capability("capability.invoke")];']
    ring1=[[-.002,0,-.002],[.002,0,-.002],[.002,0,.002],[-.002,0,.002]]
    ring2=[[x,.005,z] for x,_,z in ring1]
    rows.extend([base.loft("pose_anchor",[ring1,ring2],caps=True,samples=2),
                 base.invoke("pose_anchor_10d","manifold.compile_10d",f'{{mesh:pose_anchor,entity_iri:"{ASSET}#motion-anchor"}}'),
                 base.invoke("skl2","kinetics.compile_skl2_rig",f'{{source:pose_anchor_10d,joints:{joint_code(JOINTS)}}}')])
    points,_=base.decode_geometry(source_leaf)
    binds=",".join(f'{{iri:"{iri}",world_position_m:{json.dumps(pos)},world_rotor_wxyz:[1,0,0,0]}}'
                   for iri,_,pos,_ in JOINTS)
    morphs=surfaces_for_motion(points)
    rows.append(base.invoke("moving","kinetics.bind_skin_and_morphs",f'''{{source:"primary",rig:skl2.rig,
      binds:[{binds}], actor_group_iri:"{ASSET}",context_iri:"{ASSET}",method:"envelope",
      falloff_m:0.009,morph_targets:{morphs}}}'''))
    base.execute_vibe(folder,base.source(rows,{SLUG+".10d":"moving.container_10d"}),
                      "motion.hmc",[("primary","10d",source_leaf)])
    return folder/"export"/(SLUG+".10d")

def section_map(path):
    data=path.read_bytes()
    at,count=struct.unpack_from("<II",data,56)
    result={}
    for i in range(count):
        q=at+i*24
        start,length=struct.unpack_from("<II",data,q+4)
        result[data[q]]=data[start:start+length]
    return result

def replay_motion(path, destination):
    coords,faces=base.decode_geometry(path)
    sections=section_map(path)
    mid=sections[15]
    candidates=[off for off in range(112,len(mid),48) if struct.unpack_from("<H",mid,off+8)[0]==0x201]
    assert len(candidates)==1,candidates
    entry=candidates[0]
    sec=struct.unpack_from("<I",mid,entry+20)[0]
    off,length=struct.unpack_from("<QQ",mid,entry+28)
    morph=sections[sec][off:off+length]
    magic,version,count,n,flags,scale=struct.unpack_from("<4sHHIIf",morph)
    assert magic==b"MRP1" and version==1 and count==3 and n==len(coords) and flags&1
    pose=[list(p) for p in coords]
    numbers=[0]*count
    altered=[set() for _ in range(count)]
    for dx,dy,dz,nx,ny,nz,slot,tx,ty,vertex in struct.iter_unpack("<3h3bB2bI",morph[32:]):
        assert slot<count and vertex<n and vertex not in altered[slot]
        altered[slot].add(vertex)
        numbers[slot]+=1
        for axis,v in enumerate((dx,dy,dz)):
            pose[vertex][axis]+=v*scale/32767
    for slot in range(count):
        assert numbers[slot]>5
    displacements=[[1000*(pose[i][a]-coords[i][a]) for a in range(3)] for i in range(n)]
    areas=[]
    for state in (coords,pose):
        contour=field.cut_contours([tuple(state[v] for v in tri) for tri in faces],[0,1,0,.0018])
        nested=contour["cavities"]
        assert nested,nested
        areas.append(max(row["areaMm2"] for row in nested))
    assert areas[1]<areas[0]-1,(areas,altered)
    shift=max(-displacements[i][2] for i in altered[2])
    assert shift>0.5
    skl1=[data for data in sections.values() if data[:4]==b"SKL1"]
    assert skl1,"Sealed primary does not carry native skin weights"
    assert all(pose[i]==list(coords[i]) for i in range(n) if not any(i in a for a in altered))
    for slot,label in enumerate(MORPHS[:2]):
        assert any(abs(displacements[i][0])>.2 for i in altered[slot]),label
    base.save(destination,{"input":spec(path),"skin":True,"morphTargetSlots":dict(zip(MORPHS,numbers)),
        "rimaOpenAndAdductedAreaMm2":areas,"maximumEpiglotticPosteriorDeflectionMm":shift,
        "unaffectedVerticesIdentityPreserved":True,
        "modelScope":"Independent quantitative replay of sealed native MRP1 position records and bound SKL1/SKL2. Rest and controlled partial adduction, not a physiological phonation, contact, or swallowing simulation."})

if __name__=="__main__" and sys.argv[1:2]==["rig"]:
    path=motion_native()
    replay_motion(path,path.parent.parent/"motion-execution.json")


def sample_native_lumen(path):
    from collections import deque
    from itertools import product
    lattice=field.field_lattice(path)
    origin,spacing,size,level,distance=lattice
    def lookup(point):
        return tuple(round((v/1000-o)/s) for v,o,s in zip(point,origin,spacing))
    def mm(cell):
        return [1000*(o+s*j) for o,s,j in zip(origin,spacing,cell)]
    steps=[tuple(sign*v for v in step) for step in product((0,1),repeat=3) if any(step) for sign in (-1,1)]
    def anatomy_region(point):
        x,y,z=point
        outer,inside=distances(x,y,z,yz_data(y,z,"whole"))
        return inside<-0.15 and (y>-75.6 and z<57.3) and (y<61 and abs(x)<18)
    def seed(goal):
        node=lookup(goal)
        choices=[]
        for raw in product((-1,0,1),repeat=3):
            aim=tuple(i+j for i,j in zip(node,raw))
            if all(0<=i<n for i,n in zip(aim,size)) and anatomy_region(mm(aim)) and distance(aim)>0:
                choices.append((math.dist(mm(aim),goal),aim))
        assert choices,goal
        return min(choices)[1]
    coords={"right-naris":(-4,37,54),"left-naris":(4,37,54),"right-choana":(-6,49,-19),
            "left-choana":(6,49,-19),"nasopharynx":(0,43,-24),"vestibule":(0,18,-6),
            "rima":(0,-1.8,3),"infraglottis":(0,-13,1),"cricoid":(0,-24,0),"cervical-trachea":(0,-67,0)}
    cells={name:seed(p) for name,p in coords.items()}
    def trace(a,b):
        src,goal=cells[a],cells[b]
        found={src:None}
        pending=deque([src])
        while pending:
            p=pending.popleft()
            if p==goal:
                route=[]
                while p is not None:
                    route.append(p)
                    p=found[p]
                return {"from":a,"to":b,"stepCount":len(route)-1,"routeMm":[mm(q) for q in route[::-1]],
                        "minimumSignedClearanceMm":1000*min(distance(q) for q in route)}
            for step in steps:
                q=tuple(i+j for i,j in zip(p,step))
                if q not in found and all(0<=i<n for i,n in zip(q,size)) and distance(q)>0 and anatomy_region(mm(q)):
                    found[q]=p
                    pending.append(q)
        raise ValueError(f"Disconnected renderer throat at {a} to {b}, visited {len(found)} nodes")
    chain=["nasopharynx","vestibule","rima","infraglottis","cricoid","cervical-trachea"]
    pairs=[(f"{side}-naris",f"{side}-choana") for side in ("left","right")]
    pairs+=[(f"{side}-choana","nasopharynx") for side in ("left","right")]+list(zip(chain,chain[1:]))
    routes=[trace(*pair) for pair in pairs]
    points={
        "left-inferior-meatus":(7,36,20),"left-middle-meatus":(8,43.0,20),"left-superior-meatus":(8,51.2,20),
        "right-inferior-meatus":(-7,36,20),"right-middle-meatus":(-8,43,20),"right-superior-meatus":(-8,51.2,20),
        "nasal-septum":(0,48,20),"laryngeal-wall":(14,6,2),"anterior-tracheal-wall":(0,-47,9),
        "posterior-airway-exterior":(0,-47,-17),
        "left-ventricle":(11,6.8,1.4),"right-ventricle":(-11,6.8,1.4),
        "left-true-fold-lateral":(9,-1.8,1.4),"right-true-fold-lateral":(-9,-1.8,1.4),
        "left-vestibular-fold-lateral":(11,12.4,1.4),"right-vestibular-fold-lateral":(-11,12.4,1.4),
    }
    signed={}
    for key,point in points.items():
        signed[key]=dict(pointMm=point,distanceMm=1000*field.sample_tetra(lattice,point))
    val=lambda k:signed[k]["distanceMm"]
    for name in ("left","right"):
        assert all(val(name+"-"+s)>0 for s in ("inferior-meatus","middle-meatus","superior-meatus","ventricle")),signed
        assert all(val(name+"-"+s)<0 for s in ("true-fold-lateral","vestibular-fold-lateral")),signed
    assert val("nasal-septum")<0 and val("laryngeal-wall")<0 and val("anterior-tracheal-wall")<0 and val("posterior-airway-exterior")>0,signed
    outlets={}
    for name,polyline in {
        "left-nares-to-exterior":[(4,37.5,52),(3.6,36.8,55.7),(3.7,36.5,58.5)],
        "right-nares-to-exterior":[(-4,37.5,52),(-3.6,36.8,55.7),(-3.7,36.5,58.5)],
        "distal-cervical-open-cut":[(0,-68,0),(0,-74,0),(0,-77.3,0)],
    }.items():
        proof=field.signed_series(lattice,polyline,step=.30)
        assert proof["positivePath"],(name,proof)
        outlets[name]=proof
    return dict(field=spec(path),resolvedDimensions=size,refinementLevel=level,neighbors=len(steps),outlets=outlets,
                anatomyMaskedRoutes=routes,signedControls=signed,
                routeMask="Author-defined native same-frame internal airway excludes exterior detours. Every admitted path node independently has positive SDFB sign.")

def contour_table(primary_):
    mesh=field.mesh_surface(primary_)
    checks=[
        ("nasal-bilateral-meatus-level",[0,0,1,-.020],2),
        ("paired-narial-vestibules",[0,0,1,-.052],2),
        ("common-choanal-receiving-nasopharynx",[0,0,1,.025],1),
        ("rima-glottidis",[0,1,0,.0018],1),
        ("laryngeal-ventricle-level",[0,1,0,-.0068],1),
        ("cricoid",[0,1,0,.0228],1),
        ("cervical-trachea",[0,1,0,.063],1),
    ]
    measures=[]
    for name,plane,expected in checks:
        cuts=field.cut_contours(mesh,plane)
        significant=[d["areaMm2"] for d in cuts["cavities"] if d["areaMm2"]>3]
        assert not cuts["openVertices"] and len(significant)==expected,(name,cuts["openVertices"],significant)
        measures.append(dict(name=name,plane=plane,lumenContourAreasMm2=sorted(significant),
                             additionalSub3Mm2Contours=sum(r["areaMm2"]<=3 for r in cuts["cavities"])))
    assert measures[3]["lumenContourAreasMm2"][0]<.65*measures[4]["lumenContourAreasMm2"][0]
    return measures

if __name__=="__main__" and sys.argv[1:2]==["anatomy"]:
    path=primary()
    base.save(evidence_root()/"airway-metrology.json",{
        "recorded":spec(path),"meshContours":contour_table(path),
        "nativeSigned":sample_native_lumen(field_folder("whole")/(SLUG+".sdfb")),
    })

def selected_sections():
    directory=cut_directory()/"export/sections"
    data={}
    for name,(scope,plane) in cut_candidates().items():
        path=directory/(name+".json")
        cut=json.loads(path.read_bytes())
        assert cut["source_sha256"]==spec(cut_source(scope))["sha256"]
        assert all(abs(v-w)<2e-7 for v,w in zip(plane,cut["plane_abcd"]))
        data[name]=(scope,plane,path,cut)
    selections={}
    whole=field.mesh_surface(primary())
    for prescribed,options in [
        ("midsagittal-nasopharynx-larynx",["midsagittal-nasopharynx-larynx",*(k for k in data if "vestibule-companion" in k)]),
        ("coronal-glottic-ventricle",["coronal-glottic-ventricle",*(k for k in data if "ventricle-companion" in k)]),
        ("axial-cricoid-trachea",["axial-cricoid-trachea"]),
    ]:
        chosen=None
        for name in options:
            scope,plane,path,cut=data[name]
            if cut["cut_wall_triangles"]<200 or cut["lumen_triangles"]<350:
                continue
            groups={g["iri"] for g in cut["pick_groups"]}
            if groups!={WALL,CAVITIES["lower" if scope=="lower" else "upper"]}:
                continue
            mesh=field.mesh_surface(field_source(scope))
            contour=field.cut_contours(mesh,plane)
            positives=[q for q in contour["cavities"] if q["areaMm2"]>5]
            if len(positives)!=1 or contour["openVertices"]:
                continue
            if name==prescribed and prescribed!="axial-cricoid-trachea":
                # Keep the original exact cuts for morphology and use a localized cross-section for picking.
                continue
            chosen=(name,scope,plane,path,cut,positives[0])
            break
        assert chosen,("No isolated native pick",prescribed,[(n,data[n][3]["lumen_triangles"]) for n in options])
        name,scope,plane,path,cut,positive=chosen
        _,p0,reference,exact=data[prescribed]
        dot=sum(v*w for v,w in zip(plane[:3],p0[:3]))
        angle=math.degrees(math.acos(max(-1,min(1,dot))))
        registered=field.cut_contours(whole,plane)
        assert not registered["openVertices"],registered["openVertices"]
        physical=max(registered["cavities"],key=lambda hit:hit["areaMm2"])
        relative=abs(physical["areaMm2"]-positive["areaMm2"])/physical["areaMm2"]
        delta=1000*math.dist(physical["centroidM"],positive["centroidM"])
        assert relative<.08 and delta<2,(name,relative,delta)
        selections[prescribed]=dict(section=name,referencePlane=p0,plane=plane,
            fullPrimaryContourAreaMm2=physical["areaMm2"],registeredAreaRelativeDifference=relative,
            centroidRegistrationDeltaMm=delta,
            additionalWholePrimaryContourAreasMm2=[r["areaMm2"] for r in registered["cavities"] if r!=physical],
            companionAngleDegrees=angle,source=spec(field_source(scope)),
            reference=spec(reference),referenceSource=spec(cut_source(data[prescribed][0])),descriptor=spec(path),targetLumen=CAVITIES["lower" if scope=="lower" else "upper"],
            referenceWallTriangles=exact["cut_wall_triangles"],referenceLumenTriangles=exact["lumen_triangles"],
            lumenTriangles=cut["lumen_triangles"],wallTriangles=cut["cut_wall_triangles"],
            cavityAreaMm2=positive["areaMm2"],cavityCentroidM=positive["centroidM"],
            reason=("Exact axial localized transverse cut through cricoid–subglottic continuum." if name==prescribed
                else "Exact longitudinal plane retained for morphology. The open-ended airway needs a same-frame oblique section for a bounded lumen pick under rule 9d."))
    return selections

def semantic_text(run,selections):
    rows=[NOTICE, f"""@prefix a: <{NS}> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .
@prefix prov: <http://www.w3.org/ns/prov#> .
<{ASSET}> a a:DetachedRespiratoryTeachingModel ; rdfs:label "Adult nasal, laryngeal and cervical tracheal conducting airway"@en ;
  a:hasTissueSurface <{WALL}> ; a:coordinateUnit "metre" ;
  a:clinicalReviewState "pending" ; a:registrationStatus "detached local +X left, +Y superior, +Z anterior" ;
  a:hasLumen <{CAVITIES["upper"]}>, <{CAVITIES["lower"]}> ;
  dct:creator <https://www.linkedin.com/in/ubiquitous/> ;
  dct:rights "{base.COPYRIGHT}" ; dct:license <{base.LICENSE_URI}> .
<{WALL}> a a:TissueSurface .
<{CAVITIES["upper"]}> a a:AirwayLumen ; a:communicatesVia <{ASSET}#rima-glottidis> .
<{CAVITIES["lower"]}> a a:AirwayLumen ; a:communicatesVia <{ASSET}#rima-glottidis> ;
  a:hasRegionalPart <{ASSET}#cervical-trachea> .
<{ASSET}#rima-glottidis> a a:AirwayOpening .
<{ASSET}#laryngeal-ventricle> a a:PairedLateralAirwayRecess ; a:above <{ASSET}#rima-glottidis> ;
  a:below <{ASSET}#vestibular-folds> .
<{ASSET}#vestibular-folds> a a:PairedTissueFolds .
"""]
    for region,(code,label) in FMA.items():
        rows.append(f'<{ASSET}#{region}> a:depictsAnatomy <http://purl.org/sig/ont/fma/fma{code}> ; rdfs:label "{label}"@en .')
        rows.append(f'<{ASSET}> a:hasRegionalPart <{ASSET}#{region}> .')
    for region,(code,_) in UBERON.items():
        rows.append(f'<{ASSET}#{region}> a:depictsAnatomy <http://purl.obolibrary.org/obo/UBERON_{code}> .')
    for uri in SOURCES:
        rows.append(f'<{ASSET}> dct:source <{uri}> .')
    for k,v in selections.items():
        path="outputs/sections/"+v["section"]+".json"
        label=("Exact axial cricoid and cervical tracheal airway" if k.startswith("axial") else "Oblique supraglottic laryngeal vestibule" if k.startswith("mid") else "Oblique ventricular-level supraglottic airway")
        rows.append(f'<{ASSET}#{k}> a a:AnatomicalSection ; a:sectionKey "{k}" ; rdfs:label "{label}"@en ; a:sectionLumen <{v["targetLumen"]}> ; a:packageMember "{path}" .')
    for name,address in zip(MORPHS,("left-true-vocal-fold","right-true-vocal-fold","epiglottic-hinge")):
        rows.append(f'<{ASSET}#{name}> a a:NativeMorphTarget ; a:hasMotionTarget <{ASSET}#{address}> .')
    n3="\n".join(rows)+"\n"
    base.write_text(run/"element.n3",n3)
    base.write_text(run/"element.shacl.ttl",NOTICE+f'''@prefix a: <{NS}> .
@prefix sh: <http://www.w3.org/ns/shacl#> .
<{ASSET}#AssetShape> a sh:NodeShape ; sh:targetNode <{ASSET}> ;
 sh:property [sh:path a:hasLumen ; sh:minCount 2 ; sh:maxCount 2 ; sh:class a:AirwayLumen] ;
 sh:property [sh:path a:coordinateUnit ; sh:hasValue "metre"] .
<{ASSET}#LumenShape> a sh:NodeShape ;
 sh:targetClass a:AirwayLumen ;
 sh:nodeKind sh:IRI .
<{ASSET}#RimaTypeShape> a sh:NodeShape ;
 sh:targetNode <{ASSET}#rima-glottidis> ;
 sh:class a:AirwayOpening .
''')
    base.write_text(run/"element.shex",NOTICE+f'''PREFIX a: <{NS}>
START = @<Model>
<Model> {{ a:hasLumen @<Lumen> {{2}} ; a:hasTissueSurface IRI }}
<Lumen> {{ a:communicatesVia IRI }}
''')
    base.write_text(run/"partonomy-rules.n3",NOTICE+f'''@prefix a: <{NS}> .
{{ ?x a:hasRegionalPart ?part . ?part a:hasRegionalPart ?sub }} => {{ ?x a:hasRegionalPart ?sub }} .
''')
    base.write_text(run/"authorship.n3",NOTICE+f'''@prefix dct: <http://purl.org/dc/terms/> .
<{ASSET}> dct:creator <https://www.linkedin.com/in/ubiquitous/> ;
 dct:rights "{base.COPYRIGHT}" ; dct:license <{base.LICENSE_URI}> .
''')
    base.write_text(run/"manifest.q42.yaml",NOTICE+f'''schema: yaml-ld-q42/v2
assetId: "{ASSET}"
asset_id: "{ASSET}"
jobId: RESP-AIRWAY
status: engineering-candidate
coordinateUnit: metre
anatomicalChart: [left, superior, anterior]
asset:
  geometry: {SLUG}.10d
  field: {SLUG}.sdfb
  semantics: {SLUG}.q42
strata:
  L0: Signed airway and mucocartilaginous wall
  L1: Native SKL2, SKL1 skin and sparse teaching morphs
  L2: Geometric connected lumen, uncalibrated flow
  L3: Unmodeled
  L4: Adult gross conducting airway morphology
  L5: Unmodeled
  L6: L6QuantumPhysics
  L6QuantumPhysics: Unmodeled
rights:
  copyright: "{base.COPYRIGHT}"
  license: "{base.LICENSE}"
  licenseIri: "{base.LICENSE_URI}"
''')
    base.write_text(run/"species.md",NOTICE+f'\n{SCOPE}\n\n{OPEN_SCOPE}\n')
    logs=[]
    for stem in ("element",SLUG):
        vault=run/(stem+".q42")
        if not vault.exists():
            base.native(["compile","--source",run/"element.n3","--out",vault,"--format","n3"],run/(stem+"-compile.log"))
        q=f"SELECT ?s ?p ?o WHERE {{ ?s ?p ?o . }}"
        triples=base.sparql(vault,q,run/(stem+"-readback.json"))
        logs.append({"vault":spec(vault),"triples":sorted(triples,key=lambda r:json.dumps(r,sort_keys=True))})
    assert logs[0]["triples"]==logs[1]["triples"]
    q=f"SELECT ?lumen WHERE {{ <{ASSET}> <{NS}hasLumen> ?lumen . }}"
    bindings=base.sparql(run/"element.q42",q,run/"lumen-query.json")
    assert {r["?lumen"].strip("<>") for r in bindings}==set(CAVITIES.values()),bindings
    comm_query=f"SELECT ?a ?b WHERE {{ ?a <{NS}communicatesVia> ?b . }}"
    via=base.sparql(run/"element.q42",comm_query,run/"glottic-communication-query.json")
    assert {(row["?a"].strip("<>"),row["?b"].strip("<>")) for row in via}=={(x,ASSET+"#rima-glottidis") for x in CAVITIES.values()}
    base.save(run/"semantic-parity.json",{"graphs":logs,"lumenQuery":bindings,"glotticCommunication":via,"pass":True})

def validate_binding(run):
    base.SLUG=SLUG
    base.ASSET=ASSET
    base.PRODUCER=PRODUCER
    leaf=run/"export"/(SLUG+".10d")
    _,_,lo,hi=field.mesh_sections(leaf)
    geometric_extent=hi[1]-lo[1]
    modeled={
        "height_or_length_m":(geometric_extent,"Derived"),
        "body_mass_kg":(None,"Unknown"),
        "cortical_bmd_g_cm3":(None,"Unknown"),
        "kinematic_solver_regime":("Static enclosed SKL2 poses and independently replayed sparse SKL1 companion motions","ModelAssumption"),
        "joint_swing_twist_limits":([.34,.34,-.34,.34],"ModelAssumption"),
        "musculotendon_actuation_pathways":(None,"Unknown"),
        "multiscale_strata_l0_l6":(["L0","L1","L2","L3","L4","L5","L6QuantumPhysics"],"Derived"),
    }
    records=[dict(name=n,value=v,claim_basis=b) for n,(v,b) in modeled.items()]
    args=dict(subject_class="HumanAnatomy",asset_10d_path=str(leaf),fields=records,
              data_ttl=(run/"element.n3").read_text(encoding="utf-8"),
              shapes_ttl=(run/"element.shacl.ttl").read_text(encoding="utf-8"))
    requests=[
        {"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-03-26",
          "capabilities":{},"clientInfo":{"name":PRODUCER,"version":"1"}}},
        {"jsonrpc":"2.0","method":"notifications/initialized"},
        {"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"synth_validate_model","arguments":args}},
    ]
    import subprocess
    environment=dict(os.environ,SYNTH_INPUT_ROOT="C:/github",SYNTH_OUTPUT_ROOT=str(HERE))
    out=subprocess.run([str(base.SYNTH),"mcp"],cwd=HERE,env=environment,check=True,encoding="utf-8",
        stdout=subprocess.PIPE,stderr=subprocess.PIPE,input="\n".join(map(json.dumps,requests))+"\n",timeout=180)
    result=next(row["result"] for row in map(json.loads,out.stdout.splitlines()) if row.get("id")==2)
    data=result.get("structuredContent") or json.loads(result["content"][0]["text"])
    assert data["status"]=="pass" and data["shacl_extension_validation"]["conforms"],data
    return dict(result=data,fields=records,meshExtentsM=[b-a for a,b in zip(lo,hi)])

def build_package():
    run=HERE/"canonical"
    run.mkdir(exist_ok=True)
    bundle=run/(SLUG+".hmc")
    selections=selected_sections()
    base.save(run/"native-section-matrix.json",dict(sections=selections))
    exact_neutral_controls(run)
    semantic_text(run,selections)
    moving=HERE/RUN/"motion-native-source-trial/export"/(SLUG+".10d")
    rest_primary=primary()
    assert base.sha_mesh(rest_primary)==base.sha_mesh(moving)
    field_file=field_folder("whole")/(SLUG+".sdfb")
    proof=moving.parent.parent/"motion-execution.json"
    metrology=evidence_root()/"airway-metrology.json"
    ontology=HERE/"ontology-readback/confirmed-identities.json"
    barrier=json.loads((evidence_root()/"shield-test-native.json").read_bytes())
    if os.environ.get("W70_SCOPED")=="posterior-sampling":
        audit=json.loads((HERE/RUN/"physical-alias-audit.json").read_bytes())
        assert barrier["unexpectedExteriorReach"] and not audit["airwayReachedExteriorWithoutCrossing"]
        assert all(row["region"]=="posterior-pharyngeal-bend" for row in audit["directNativeGridAliasBridges"])
    else:
        assert barrier["unexpectedExteriorReach"] is False and barrier["rimaGate"]["remainingInfraglotticReach"] is False
    bindings={}
    def add(member,kind,path):
        assert path.is_file(),path
        bindings[member]=(f"retained-{len(bindings)}",kind,path)
    add(rest_primary.name,"10d",rest_primary)
    add("motion/"+SLUG+"-vocal-fold-epiglottic-skin.10d","10d",moving)
    add(field_file.name,"sdfb",field_file)
    add("authoring/author.py","text",HERE/"author.py")
    add("authoring/alias_audit.py","text",HERE/"alias_audit.py")
    add("verification/exact-whole-neutral-planes.json","json",run/"exact-whole-neutral-planes.json")
    add("verification/basic-field-alias-localization.json","json",HERE/RUN/"physical-alias-audit.json")
    if os.environ.get("W70_SCOPED")=="posterior-sampling":
        add("verification/refined-field-alias-test.json","json",HERE/RUN/"refined-evidence/shield-test-native.json")
        refined=HERE/RUN/"native-fields-g/whole/export/whole.sdfb"
        add("diagnostics/posterior-refined-control.sdfb","sdfb",refined)
    add("authoring/physical-rig.vibe","vibe",moving.parent.parent/"source.vibe")
    add("authoring/signed-section-candidates.vibe","vibe",cut_directory()/"source.vibe")
    if cut_source("whole") != field_source("whole"):
        assert base.sha_mesh(cut_source("whole"))==base.sha_mesh(field_source("whole"))
        add("registered/exact-sagittal-diagnostic-basic-field-source.10d","10d",cut_source("whole"))
    for scope in ("whole","upper","lower"):
        sdf=field_folder(scope)/(scope+".sdfb")
        add("registered/"+sdf.name,"sdfb",sdf)
        add("registered/"+field_source(scope).name,"10d",field_source(scope))
        add("authoring/field-"+scope+".vibe","vibe",sdf.parent.parent/"source.vibe")
        if scope=="whole":
            root=native_source(scope).parent
            add("provenance/"+scope+"-source.n3","n3",root/(scope+"-provenance.n3"))
            receipt=root.parent/"analytic"/(scope+"-conversion.log")
            receipt_json=run/(scope+"-conversion-receipt.json")
            base.save(receipt_json,json.JSONDecoder().raw_decode(receipt.read_text(encoding="utf-8").lstrip())[0])
            add("provenance/"+scope+"-conversion-receipt.json","json",receipt_json)
            analytic=(HERE/"attempt-h/analytic/whole.sdf") if RUN=="attempt-h-thin" else ((HERE/"attempt-e/analytic/whole.sdf") if RUN in ("attempt-thinned","attempt-thin-b") else root.parent/"analytic/whole.sdf")
            add("authoring/whole-analytic-grid.sdf","binary",analytic)
            if RUN in ("attempt-thinned","attempt-thin-b","attempt-h-thin"):
                add("verification/topology-preserving-collapse.json","json",root.parent/"analytic/topology-preserving-collapse.json")
    cut_root=cut_directory()/"export/sections"
    for key in dict.fromkeys([*REFERENCE_CUTS,*(x["section"] for x in selections.values())]):
        add(f"sections/{key}.json","json",cut_root/(key+".json"))
    for filename,kind in [
        ("element.n3","n3"),("element.shacl.ttl","ttl"),("element.shex","text"),
        ("partonomy-rules.n3","n3"),("authorship.n3","n3"),("manifest.q42.yaml","yaml"),
        ("species.md","text"),("element.q42","q42"),(SLUG+".q42","q42"),
        ("semantic-parity.json","json"),("native-section-matrix.json","json"),
    ]:
        add(filename,kind,run/filename)
    draw_sections(run,selections)
    add("conducting-airway-sections.svg","svg",run/"conducting-airway-sections.svg")
    for path in (proof,metrology,ontology,evidence_root()/"shield-test-native.json",evidence_root()/"direct-wall-probes.json",
                 HERE/"attempt-h/shield-test-analytic.json",HERE/"attempt-h/analytic/airway-wall-support.json"):
        add("verification/"+path.name,"json",path)
    file_expr=",".join(f'{{key:"{name}",input:"{key}",kind:"{kind}"}}' for name,(key,kind,_) in bindings.items())
    content=NOTICE.replace("# ","// ")+f"let mut asset = {{files:[{file_expr}]}};\n"
    base.execute_vibe(run,content,bundle.name,bindings.values())
    export=run/"export"
    metrics=base.inspect_leaf(export/moving.name)
    assert not metrics["hasAref"] and all(metrics[key] for key in ("hasSkl2","hasSdfb","hasHolo","hasCbld"))
    assert not any(metrics[key] for key in ("boundaryEdges","nonmanifoldEdges","unbalancedEdges","degenerateFaces"))
    assert len(metrics["shells"])==1 and metrics["coordinateWeldedEulerCharacteristic"]==-2
    model=validate_binding(run)
    base.save(run/"model-validation.json",model)
    base.SLUG=SLUG
    strict=base.reopen_overlay(run)
    preview=base.preview_overlay(run)
    base.verify_overlay(run)
    primary_dirs=base.verify_hmc_members(bundle,export,[moving.name,field_file.name,"element.q42",SLUG+".q42"])
    addresses=verify_addresses(export/moving.name,export/field_file.name)
    base.save(run/"native-verification.json",dict(nativeLeaf=metrics,bundleMemberParity=primary_dirs,
                                                rigAndBoundField=addresses))
    return selections,strict,preview

def publish_handoff():
    run=HERE/"canonical"
    size=base.inspect_leaf(run/"export"/(SLUG+".10d"))
    selections=json.loads((run/"native-section-matrix.json").read_bytes())["sections"]
    strict=run/"strict"/(SLUG+".hmc")
    preview=run/"preview"
    leaf=run/"export"/(SLUG+".10d")
    bundle=run/(SLUG+".hmc")
    assert spec(strict)["sha256"]==spec(bundle)["sha256"]
    paths={
        "leaf":leaf,"field":run/"export"/(SLUG+".sdfb"),"bundle":bundle,
        "elementVault":run/"export/element.q42","structureVault":run/"export"/(SLUG+".q42"),
    }
    thumbs=dict(front="front",side="side",threeQuarter="three-quarter")
    three={k:spec(preview/(name+"-view-assumed.png")) for k,name in thumbs.items()}
    reviews=[run/"native-section-matrix.json",run/"native-verification.json",run/"model-validation.json",
        run/"export/verification/airway-metrology.json",run/"export/verification/motion-execution.json",
        run/"export/verification/shield-test-native.json",run/"export/verification/direct-wall-probes.json"]
    sel=dict(job=JOB,assetId=ASSET,producer=PRODUCER,scope=SCOPE,openScope=OPEN_SCOPE,mode="repaired",
             packageRoot=HERE.as_posix(),files={k:spec(p) for k,p in paths.items()},threeViews=three,
             strictHmc=spec(strict),reviewEvidence=[spec(p) for p in reviews])
    selection=HERE/"selection.json"
    base.save(selection,sel)
    artifacts=sorted({selection,HERE/"author.py",strict,*paths.values(),*reviews,
        *(Path(item["path"]) for item in three.values()),
        *(p for p in run.rglob("*") if p.is_file() and "strict" not in p.relative_to(run).parts and p.suffix!=".lock")})
    base.save(HERE/"producer-handoff.json",{
       "schema":"qualia.anatomy.producer-handoff/v1","wave":70,"job":JOB,"assetId":ASSET,
       "producer":PRODUCER,"candidateRun":"canonical","packageRoot":HERE.as_posix(),
       "scope":SCOPE,"openScope":OPEN_SCOPE,"candidateMember":f"outputs/{SLUG}.10d",
       "hmc":spec(bundle),"nativeLeaf":spec(leaf),"strictHmc":spec(strict),"selection":spec(selection),
       "reopenMatch":True,"sections":selections,"meshTriangleCount":size["meshTriangles"],"artifacts":[spec(p) for p in artifacts],
       "producerVisualReview":"Inspected front, side and three-quarter native images with nasal roof and tracheal rings, plus geometric section controls for the internal folds and true lumen.",
    })

if __name__=="__main__" and sys.argv[1:2]==["handoff"]:
    publish_handoff()



def local_lofts(scope):
    # Registered tissue coupon for transverse cut verification.
    # The whole retains the complete continuous airway geometry.
    n=64
    angle=[math.tau*i/n for i in range(n)]
    ys=([.65,2,3.5,5.2,6.8,8.2,9.8,11.2,12.4,14.6,17,19,22,25,28.5] if scope=="upper"
        else [-75.7,-72,-70,-68,-66,-64,-62,-60,-58,-56,-54,-52,-50,-48,-46,-44,-42,-40,-38,-36,-34,-32,-29,-27,-25,-23,-21,-18,-15,-12,-9,-6,-3.1])
    outer=[]
    inner=[]
    for y in ys:
        center=profile(THROAT,y)[0]
        curves=[[],[]]
        for t in angle:
            vx,vz=math.cos(t),-math.sin(t)
            def radius(is_inner):
                lo,hi=0,30
                for k in range(22):
                    r=(lo+hi)/2
                    x,z=r*vx,center+r*vz
                    data=yz_data(y,z,scope)
                    dz,a,b,ao,bo,_,_,_,_=data
                    inside=distances(x,y,z,data)[1]
                    phi=inside if is_inner else min(ellipse(ao,bo,abs(x),dz),inside-2.5)
                    if phi<0:
                        lo=r
                    else:
                        hi=r
                return (lo+hi)/2
            for idx in range(2):
                r=radius(idx==1)
                curves[idx].append((.001*r*vx,.001*y,.001*(center+r*vz)))
        outer.append(curves[0])
        inner.append(curves[1])
    blocks=[NOTICE.replace("# ","// "),'requires [capability("capability.invoke")];']
    def loft_linear(name,profile):
        return base.invoke(name,"manifold.loft",f'{{sections:{json.dumps(profile)},interpolation:"linear",samples:1,caps:false}}')
    for key,rows in [("outer_shell",outer),("inner_shell",inner[::-1]),("lower_rim",[inner[0],outer[0]]),
                     ("upper_rim",[outer[-1],inner[-1]])]:
        blocks.append(loft_linear(key,rows))
    blocks.extend([base.assemble_vibe("local_parts",["outer_shell","inner_shell","lower_rim","upper_rim"]),
        base.invoke("wall_mesh","manifold.realize_instances",'{instances:{prototype:local_parts.mesh,points:[[0,0,0]]}}')])
    iri=ASSET+"#same-frame-"+scope+"-section-source"
    cavity=CAVITIES[scope]
    blocks.append(base.invoke("sealed","manifold.seal_sdf_brick_10d",
                             f'{{mesh:wall_mesh,entity_iri:"{iri}",wall_iri:"{WALL}",lumen_iri:"{cavity}",resolution:48,padding:0.003,narrow_band_voxels:4.0}}'))
    path=HERE/"local-profile-fields"/scope
    base.execute_vibe(path,base.source(blocks,{scope+"-field-source.10d":"sealed.asset",scope+".sdfb":"sealed.field"}),"fields.hmc")

if __name__=="__main__" and sys.argv[1:2]==["local"]:
    local_lofts(sys.argv[2])



def thin_native_source():
    import heapq
    from collections import Counter
    corrected=RUN=="attempt-h-thin"
    q=HERE/("attempt-h" if corrected else "attempt-e")/"source-whole/whole-archetype.10d"
    points,raw=base.decode_geometry(q)
    faces=dict(enumerate(raw))
    adjacent=[set() for _ in points]
    point_faces=[set() for _ in points]
    for k,row in faces.items():
        for i in row:
            point_faces[i].add(k)
            adjacent[i].update(v for v in row if v!=i)
    def squared_distance(a,b):
        return sum((x-y)**2 for x,y in zip(points[a],points[b]))
    queue=[(squared_distance(a,b),a,b) for a,p in enumerate(adjacent) for b in p if a<b]
    heapq.heapify(queue)
    longest=0
    protected=RUN in ("attempt-thin-b","attempt-h-thin")
    while queue and len(faces)>(31000 if corrected else 34000 if protected else 36000):
        dist,u,v=heapq.heappop(queue)
        if v not in adjacent[u] or dist!=squared_distance(u,v):
            continue
        if dist>.0014**2:
            break
        if protected and any(.008<abs(points[i][0])<.016 and .048<points[i][1]<.063 and .028<points[i][2]<.045 for i in (u,v)):
            continue
        shared=point_faces[u]&point_faces[v]
        if len(shared)!=2 or len(adjacent[u]&adjacent[v])!=2:
            continue
        p=tuple((a+b)*.5 for a,b in zip(points[u],points[v]))
        victims=(point_faces[u]|point_faces[v])-shared
        okay=True
        for k in victims:
            row=faces[k]
            a,b,c=(points[j] for j in row)
            before=base.cross(base.sub(b,a),base.sub(c,a))
            a,b,c=(p if j in (u,v) else points[j] for j in row)
            after=base.cross(base.sub(b,a),base.sub(c,a))
            if base.dot(before,after)<=.20*math.sqrt(base.dot(before,before)*base.dot(after,after)):
                okay=False
                break
        if not okay:
            continue
        previous=adjacent[u]|adjacent[v]
        for k in sorted(shared):
            row=faces.pop(k)
            for i in row:
                point_faces[i].discard(k)
        for k in list(point_faces[v]):
            faces[k]=tuple(u if w==v else w for w in faces[k])
            point_faces[u].add(k)
        points[u]=p
        longest=max(longest,math.sqrt(dist))
        adjacent[v].clear()
        point_faces[v].clear()
        for j in previous|{u}:
            adjacent[j]={i for k in point_faces[j] for i in faces[k] if i!=j}
        for j in adjacent[u]:
            a,b=sorted((j,u))
            heapq.heappush(queue,(squared_distance(a,b),a,b))
    edges=Counter(tuple(sorted((a,b))) for face in faces.values() for a,b in zip(face,face[1:]+face[:1]))
    assert set(edges.values())=={2},Counter(edges.values())
    pos={a for f in faces.values() for a in f}
    remap={a:i for i,a in enumerate(sorted(pos),1)}
    out=HERE/("attempt-h-thin" if corrected else "attempt-thin-b" if protected else "attempt-thinned")
    analog=out/"analytic"
    analog.mkdir(parents=True,exist_ok=True)
    mesh=analog/"whole.obj"
    if not mesh.exists():
        with mesh.open("x",encoding="utf-8",newline="\n") as stream:
            stream.write(NOTICE)
            for k in sorted(pos):
                stream.write("v "+" ".join(f"{v:.11g}" for v in points[k])+"\n")
            for t in faces.values():
                stream.write("f "+" ".join(str(remap[k]) for k in t)+"\n")
    base.save(analog/"topology-preserving-collapse.json",dict(original=spec(q), originalFaces=len(raw), retainedFaces=len(faces),
        longestSingleEdgeCollapseMm=1000*longest,pairedEdges=len(edges), collapseRule="Link condition and oriented non-flipping adjacent faces"))
    asset=out/"source-whole"
    attr=base.COPYRIGHT+"; original analytic airway study; "+base.LICENSE_URI
    if not asset.exists():
        base.native(["convert-3d","--source",mesh,"--out",asset,"--license","CC-BY-NC-ND-4.0",
                    "--uri",ASSET+"#whole-source-geometry","--creator","Timothy Charles Holborn","--attribution",attr],
                    analog/"whole-conversion.log")

if __name__=="__main__" and sys.argv[1:2]==["thin"]:
    thin_native_source()


def draw_sections(run,picks):
    from html import escape
    primary_path=primary()
    mesh=field.mesh_surface(primary_path)
    infos=[
        ("Nasal meatal level", [0,0,1,-.020], mesh, "Paired nasal lumina and medial septum"),
        ("Laryngeal ventricle", (picks.get("coronal-glottic-ventricle") or {"plane":[0,1,0,-.0068]})["plane"], field.mesh_surface(field_source("upper")),
         "Lateral extensions between vestibular and true folds"),
        ("Rima glottidis", [0,1,0,.0018], mesh, "Narrow glottic opening"),
        ("Cricoid and cervical trachea", [0,1,0,.0228], field.mesh_surface(field_source("lower")),
         "Infraglottic airway and cricoid wall"),
    ]
    svg=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1190 823" role="img">',
         f'<title>Conducting-airway sections</title><desc>{base.COPYRIGHT}. {base.LICENSE} {base.LICENSE_URI}.</desc>',
         '<rect width="1190" height="823" fill="#f3f4f2"/>',
         '<text x="42" y="61" font-size="30" font-family="sans-serif" fill="#15303a">Conducting-airway sections</text>']
    for i,(title,plane,surface,description) in enumerate(infos):
        col,row=i%2,i//2
        origin=(42+col*566,100+row*345)
        cut=field.cut_contours(surface,plane)
        shapes=sorted(cut["loops"],key=lambda x:(x["nestingDepth"],-x["areaMm2"]))
        points=[p for shape in shapes if shape["areaMm2"]>.15 for p in shape["sectionCoordinates"]]
        assert points,title
        lo=[min(p[d] for p in points) for d in range(2)]
        hi=[max(p[d] for p in points) for d in range(2)]
        s=min(440/(hi[0]-lo[0]),200/(hi[1]-lo[1]))
        left,top=origin
        svg.append(f'<rect x="{left}" y="{top}" width="536" height="325" rx="12" fill="#fff"/>')
        svg.append(f'<text x="{left+22}" y="{top+37}" font-family="sans-serif" font-size="19" fill="#173740">{escape(title)}</text>')
        svg.append(f'<text x="{left+22}" y="{top+296}" font-family="sans-serif" font-size="15" fill="#3b5660">{escape(description)}</text>')
        for shape in shapes:
            if shape["areaMm2"]<.15:
                continue
            pos=[]
            for x,y in shape["sectionCoordinates"]:
                px=left+268+(x-(lo[0]+hi[0])*.5)*s
                py=top+160-(y-(lo[1]+hi[1])*.5)*s
                pos.append(f"{px:.2f},{py:.2f}")
            fill="#067f96" if shape["nestingDepth"]%2 else "#ebae9b"
            svg.append(f'<polygon fill="{fill}" stroke="#24414b" stroke-width="1.1" points="{" ".join(pos)}"/>')
        svg.append(f'<path d="M {left+365} {top+258} h {s*.010:.2f}" fill="none" stroke="#24414b" stroke-width="2"/>')
        svg.append(f'<text x="{left+365}" y="{top+274}" font-family="sans-serif" font-size="12" fill="#3b5660">10 mm</text>')
    svg.append('<text x="43" y="800" font-family="sans-serif" font-size="14" fill="#24414b">Pink shows tissue contours. Blue shows bounded native lumen sections.</text></svg>')
    base.write_text(run/"conducting-airway-sections.svg","\n".join(svg)+"\n")

if __name__=="__main__" and sys.argv[1:2]==["plate"]:
    draw_sections(HERE/"canonical",{})




def verify_addresses(leaf,raw):
    sections=section_map(leaf)
    payload=sections[16]
    assert payload.startswith(b"SKL2")
    version,_,count=struct.unpack_from("<HHH",payload,4)
    assert version==2 and count==len(JOINTS)
    rows=[]
    all_cbld=sections[8]
    for iri,parent,_,limit in JOINTS:
        digest=0xcbf29ce484222325
        for value in iri.encode("utf-8"):
            digest=((digest^value)*0x100000001b3)&0xffffffffffffffff
        digest&=0x0fffffffffffffff
        pattern=digest.to_bytes(8,"little")
        at=payload.index(pattern,32)
        assert payload.find(pattern,at+8)<0 and iri.encode() in all_cbld
        slot=struct.unpack_from("<H",payload,at+8)[0]
        assert slot==(65535 if parent is None else parent),(iri,slot)
        rows.append(dict(iri=iri,parent=slot,nativeJointOffset=at,semanticId=f"{digest:016x}",authoredLimitRad=limit))
    assert sections[24]==raw.read_bytes()
    return dict(nativeJointCount=count,allNominalAddressesPresent=True,externalAndEmbeddedSDFBIdentical=True,rows=rows)









def transport_barrier_diagnostic(kind):
    from collections import deque
    from itertools import product
    if kind=="analytic":
        path=HERE/("attempt-h" if RUN in ("attempt-h","attempt-h-thin") else "attempt-e")/"analytic/whole.sdf"
        with path.open("rb") as f:
            magic,n,*frame=struct.unpack("<8sI6f",f.read(36))
            assert magic==b"Q42SDF16"
            scalar=array("f")
            scalar.fromfile(f,n**3)
        origin,pitch,size=frame[:3],frame[3:],[n]*3
        def distance(idx):
            x,y,z=idx
            return scalar[x+n*y+n*n*z]-.00000031
    else:
        path=field_folder("whole")/(SLUG+".sdfb")
        origin,pitch,size,_,distance=field.field_lattice(path)
    positions=[[1000*(o+d*i) for i in range(n)] for o,d,n in zip(origin,pitch,size)]
    steps=[tuple(sign*v for v in step) for step in product((0,1),repeat=3) if any(step) for sign in (-1,1)]
    def coord(p):
        return [positions[a][p[a]] for a in range(3)]
    def cell(p):
        return tuple(min(range(len(pos)),key=lambda i:abs(pos[i]-goal)) for pos,goal in zip(positions,p))
    interior=cell((0,-23,0))
    seeds={name:cell(p) for name,p in {"cricoid":(0,-23,0),"right-naris":(-4,37,54),"left-naris":(4,37,54),
      "nasopharynx":(0,45,-25),"vestibule":(0,17,-5),"glottis":(0,-1.8,3),"distal-cervical":(0,-67,0)}.items()}
    assert all(distance(q)>0 for q in seeds.values()),{k:(coord(q),distance(q)) for k,q in seeds.items()}
    assert distance(interior)>0,(kind,interior,coord(interior),distance(interior))
    def allowed(idx):
        return all(0<=v<n for v,n in zip(idx,size)) and positions[1][idx[1]]>-73.7 and positions[2][idx[2]]<56.0
    def flood(anchor,filters=lambda _:True, permits=lambda _a,_b:True):
        visited=set(anchor)
        pending=deque(visited)
        while pending:
            p=pending.popleft()
            for e in steps:
                q=tuple(a+b for a,b in zip(p,e))
                if q not in visited and allowed(q) and distance(q)>0 and filters(q) and permits(p,q):
                    visited.add(q)
                    pending.append(q)
        return visited
    route=flood([interior])
    reach={name:q in route for name,q in seeds.items()}
    assert all(reach.values()),reach
    boundary=[p for p in route if any(i in (0,n-1) for i,n in zip(p,size))]
    marker=[[0,62.0,-22],[0,58.4,20],[0,48,20],[17.0,48.0,20],[0,7,14],[17.0,7,2],[0,-26,10.7],[0,-46,9.6]]
    controls=[{"nominalMm":p,"nearestGridPointMm":coord(cell(p)),"signedMm":1000*distance(cell(p))} for p in marker]
    if boundary:
        # Localize interfaces between the known air route and exterior. 14-edge
        # candidate crossings are collected only where both endpoints retain positive sign.
        def expected_lumen(node):
            x,y,z=coord(node)
            return distances(x,y,z,yz_data(y,z,"whole"))[1]<0
        internal={node for node in route if expected_lumen(node)}
        edges=[]
        for p in internal:
            for e in steps:
                q=tuple(a+b for a,b in zip(p,e))
                if q in route and q not in internal:
                    edges.append((p,q))
        components=[]
        points={q for p,q in edges}
        while points:
            one=points.pop()
            done={one}
            queue=[one]
            while queue:
                a=queue.pop()
                pix={tuple(a[i]+d[i] for i in range(3)) for d in product((-1,0,1),repeat=3)}
                add=points&pix
                points-=add
                done|=add
                queue.extend(add)
            samples=[coord(p) for p in done]
            components.append(dict(nodes=len(samples),
                 boundsMm=[[min(p[i] for p in samples) for i in range(3)],[max(p[i] for p in samples) for i in range(3)]]))
    else:
        components=[]
    rima={}
    if not boundary:
        mesh=primary() if primary().exists() else native_source("whole")
        plane=[0,1,0,.0018]
        c=field.cut_contours(field.mesh_surface(mesh),plane)
        opening=max(c["cavities"],key=lambda q:q["areaMm2"])
        p=max((d for d in c["loops"] if d["nestingDepth"]==1),key=lambda q:q["areaMm2"])
        polygon=[tuple(1000*v for v in node) for node in p["sectionCoordinates"]]
        def gate(a,b):
            x1,y1,z1=coord(a)
            x2,y2,z2=coord(b)
            if (y1< -1.8)==(y2< -1.8):
                return True
            t=(-1.8-y1)/(y2-y1)
            x,z=x1+t*(x2-x1),z1+t*(z2-z1)
            inside=False
            for (u,v),(s,w) in field.closed_edges(polygon):
                if (v>z)!=(w>z):
                    inside^=x<(s-u)*(z-v)/(w-v)+u
            if inside:
                return False
            return min(field.segment_distance(a,b,(x,z)) for a,b in field.closed_edges(polygon))>1.1
        upstream=cell((0,17,-5))
        assert upstream in route
        gated=flood([upstream],permits=gate)
        rima=dict(mesh=spec(mesh),plane=plane,principalOpeningMm2=opening["areaMm2"], gridToleranceMm=1.1,
                  remainingInfraglotticReach=interior in gated, upstreamNodes=len(gated))
    result={"field":spec(path),"signedGrid":size,"rimaGate":rima,"physiologicalPortsMaskedAt":{"anteriorZMm":56.0,"distalYMm":-73.7},
            "positiveConnectedRouteNodes":len(route),"multiSeedSameComponent":reach,"unexpectedExteriorReach":bool(boundary),"boundaryNodeCount":len(boundary),
            "laryngealAndNasalWallControls":controls,"interiorExteriorTransitionClusters":components,
            "note":"Ports are blocked for the exterior-reach graph, while separate unmasked patency probes verify actual nasal and tracheal rims."}
    address=(evidence_root() if kind!="analytic" else path.parent.parent)/("shield-test-"+kind+".json")
    base.save(address,result)
    print(json.dumps({k:v for k,v in result.items() if k!="interiorExteriorTransitionClusters"},ensure_ascii=False),flush=True)
    print("candidate transition clusters",len(components),flush=True)
    return result

if __name__=="__main__" and sys.argv[1:2]==["barrier"]:
    transport_barrier_diagnostic(sys.argv[2])


def add_wall_support():
    from itertools import product
    from collections import Counter
    source=HERE/"attempt-e/analytic/whole.sdf"
    run=HERE/"attempt-h/analytic"
    run.mkdir(parents=True,exist_ok=True)
    target=run/"whole.sdf"
    if target.exists():
        return
    with source.open("rb") as f:
        prefix=f.read(36)
        magic,n,*frame=struct.unpack("<8sI6f",prefix)
        assert magic==b"Q42SDF16"
        scalar=array("f")
        scalar.fromfile(f,n**3)
    origin,pitch=frame[:3],frame[3:]
    axes=[[1000*(o+d*i) for i in range(n)] for o,d in zip(origin,pitch)]
    air=set()
    interior=set()
    wall=[]
    for j,z in enumerate(axes[2]):
        for i,y in enumerate(axes[1]):
            if y<-75.7 or z>57.4:
                continue
            params=yz_data(y,z,"whole")
            for k,x in enumerate(axes[0]):
                if abs(x)>=23:
                    continue
                at=k+n*i+n*n*j
                _,lumen=distances(x,y,z,params)
                if lumen<0:
                    air.add((k,i,j))
    def physical(point):
        return [axes[i][point[i]] for i in range(3)]
    distances_grid=[]
    lookup={}
    for offset in product(range(-5,6),repeat=3):
        offset_mm=math.sqrt(sum((1000*s*d)**2 for s,d in zip(pitch,offset)))
        if not 0<offset_mm<=6.6:
            continue
        distances_grid.append((offset_mm,offset))
    for point in air:
        _,py,pz=physical(point)
        # The subglottic and tracheal sections retain their existing tissue
        # dimensions where the analytic and discrete material boundaries agree.
        reach=6.15 if py>=.25 else 4.65
        for dist,delta in distances_grid:
            if dist>reach:
                continue
            q=tuple(a+b for a,b in zip(point,delta))
            if q in air or not all(0<=v<n for v in q):
                continue
            x,y,z=physical(q)
            if y<-75.7 or z>57.4:
                continue
            at=q[0]+n*q[1]+n*n*q[2]
            if scalar[at]>.00000031:
                loss=.001*min(1.7,max(.25,reach-dist+.15))
                lookup[at]=min(lookup.get(at,0),-loss)
    tally=Counter()
    for at,distance in lookup.items():
        scalar[at]=distance
        i,j=(at//n)%n,at//(n*n)
        y,z=axes[1][i],axes[2][j]
        group=("nasal and nasopharyngeal wall" if y>=33 else "pharyngeal and laryngeal wall" if y>=.25 else "infraglottic and tracheal wall")
        tally[group]+=1
    with target.open("xb") as f:
        f.write(prefix)
        scalar.tofile(f)
    base.save(run/"airway-wall-support.json",dict(sourceGrid=spec(source),auditedGrid=spec(target),correctedSamples=dict(tally),
        originalInteriorSamplesPreserved=len(air),method="Insert support only at positive exterior nodes within the prescribed anisotropic metric margin of an actual internal airway node. The two real outlet planes and internal lumen samples are retained.",
        supportRadiusMm=dict(superior=6.15,inferior=4.65),closedOutletPlanesMm=dict(anteriorZ=57.4,distalY=-75.7)))

if __name__=="__main__" and sys.argv[1:2]==["correct"]:
    add_wall_support()



def direct_mesh_wall_probes():
    native=primary() if primary().exists() else native_source("whole")
    points,faces=base.decode_geometry(native)
    tests={
        "former-posterior-pharyngeal-slit-lower":((-0.000457,.024434,-.014523),(-.000457,.024434,-.04527)),
        "former-posterior-pharyngeal-slit-upper":((0,.0324,-.024),(0,.0324,-.048)),
        "nasal-roof-left":((.005,.047,.045),(.005,.069,.045)),
        "nasal-roof-right":((-.005,.047,.045),(-.005,.069,.045)),
        "central-nasopharyngeal-roof":((0,.053,-.025),(0,.068,-.025)),
        "left-glottic-wall":((0,-.0018,.003),(.027,-.0018,.003)),
        "right-glottic-wall":((0,-.0018,.003),(-.027,-.0018,.003)),
    }
    def hits(ray):
        origin,finish=ray
        direction=base.sub(finish,origin)
        distances=[]
        for face in faces:
            a,b,c=(points[i] for i in face)
            edge1,edge2=base.sub(b,a),base.sub(c,a)
            p=base.cross(direction,edge2)
            det=base.dot(edge1,p)
            if abs(det)<1e-15:
                continue
            off=base.sub(origin,a)
            u=base.dot(off,p)/det
            if u<0 or u>1:
                continue
            q=base.cross(off,edge1)
            v=base.dot(direction,q)/det
            if v<0 or u+v>1:
                continue
            t=base.dot(edge2,q)/det
            if 0<t<1:
                distances.append(t)
        return sorted({round(x,7) for x in distances})
    results=[]
    for name,ray in tests.items():
        cross=hits(ray)
        assert len(cross)>=2 and len(cross)%2==0,(name,cross)
        a,b=ray
        cross_mm=[[1000*(x+(y-x)*t) for x,y in zip(a,b)] for t in cross]
        material=[math.dist(a,b) for a,b in zip(cross_mm[::2],cross_mm[1::2])]
        thickness=sum(material)
        assert thickness>1.0,(name,thickness,cross_mm)
        results.append(dict(name=name,startM=a,endM=b,intersectionPositionsMm=cross_mm,wallRayThicknessMm=thickness,continuousWallIntervalsMm=material))
    base.save(evidence_root()/"direct-wall-probes.json",
        dict(nativeSource=spec(native),exactInlineMeshSha256=base.sha_mesh(native),actualWallSegmentProbes=results))
    return results

if __name__=="__main__" and sys.argv[1:2]==["direct-wall"]:
    print(direct_mesh_wall_probes(),flush=True)





def fill_posterior_wall_weakened_strips():
    src=HERE/"attempt-h/analytic/whole.sdf"
    run=HERE/"attempt-i/analytic"
    run.mkdir(parents=True,exist_ok=True)
    pathname=run/"whole.sdf"
    if pathname.exists():
        return
    with src.open("rb") as f:
        header=f.read(36)
        magic,n,*frame=struct.unpack("<8sI6f",header)
        assert magic==b"Q42SDF16"
        scalar=array("f")
        scalar.fromfile(f,n**3)
    origin,pitch=frame[:3],frame[3:]
    ax=[[1000*(o+d*j) for j in range(n)] for o,d in zip(origin,pitch)]
    modified=[]
    for j,y in enumerate(ax[1]):
        y_weight=min(1,max(0,(y-15)/5),max(0,(39-y)/5))
        if not y_weight:
            continue
        for i,x in enumerate(ax[0]):
            x_weight=min(1,max(0,(17-abs(x))/4))
            if not x_weight:
                continue
            region=y_weight*x_weight
            core=[k for k,z in enumerate(ax[2]) if -53<z<0 and
                  distances(x,y,z,yz_data(y,z,"whole"))[1]<0]
            if not core:
                continue
            # Preserve all air nodes. Fill posterior gaps only through the
            # chosen tapered external support interval.
            k0=min(core)
            reach=7.5*region
            for k in range(k0):
                z=ax[2][k]
                difference=ax[2][k0]-z
                if difference>reach:
                    continue
                idx=i+n*j+n*n*k
                if scalar[idx]>.00000031:
                    modified.append((x,y,z,1000*scalar[idx]))
                    scalar[idx]=-.001*min(1.5,reach-difference+.3)
    with pathname.open("xb") as f:
        f.write(header)
        scalar.tofile(f)
    assert modified
    bounds=[[f(row[i] for row in modified) for i in range(3)] for f in [min,max]]
    base.save(run/"posterior-wall-support.json",dict(source=spec(src),corrected=spec(pathname),modifiedExteriorNodeCount=len(modified),
        affectedBoundsMm=bounds,maximumPreviousAnalyticClearanceMm=max(row[3] for row in modified),airNodesUnchanged=True,
        taper="Posterior external tissue only. The existing internal air samples, glottic rima and physiologic crop openings remain identical."))

if __name__=="__main__" and sys.argv[1:2]==["support-posterior"]:
    fill_posterior_wall_weakened_strips()


def exact_neutral_controls(run):
    src=primary()
    matrix={}
    tris=field.mesh_surface(src)
    for key,plane in [("exact-midsagittal",[1,0,0,0]),("exact-full-coronal",[0,0,1,-.002])]:
        q=field.cut_contours(tris,plane)
        matrix[key]=dict(plane=plane,openVertices=q["openVertices"],
                         contourAreasMm2=sorted(d["areaMm2"] for d in q["cavities"]))
    nasal=matrix["exact-full-coronal"]["contourAreasMm2"]
    assert len([a for a in nasal if a>5])==2,nasal
    base.save(run/"exact-whole-neutral-planes.json",dict(model=spec(src),measurements=matrix,
        interpretation="The full exact coronal plane intersects two nasal lumina. It is a neutral geometry control and carries no ventricular pick. The local exact coronal profile is open longitudinally, and its genuine ventricular-level pick is on the registered oblique companion."))





if __name__=="__main__" and sys.argv[1:2]==["package"]:
    build_package()




