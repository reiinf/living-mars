"""Small, separately attributed numeric digitization; no images distributed.
Offline reproduction needs only the Python stdlib. Optional --pdf inspects native
figure objects from the hash-matched primary paper using PyMuPDF and PIL."""
import csv, io, pathlib, hashlib, sys, collections
HERE=pathlib.Path(__file__).parent
PDF_SHA='46b2bff96e92eda440124c1bdc3041175fb7ef386c10056f6914db1c0cf89fba'
# x,y = native embedded Fig3 image pixels, origin top left. Two series chosen
# for a temperature-only upper integration window selected prior to prediction.
P3={5:((256,127.5),(259,150),(273,143.5),(283,113),(315.5,142),(346,111)),
    20:((323,190.5),(330.7,174.7),(339.5,165))}
# Figure 2: three unambiguously separated snapshots of each example curve,
# plus final visible symbols at 90 min for diamonds/circles. No full images.
# Entries are xx,yy pairs in original image (xref3), sorted by elapsed time.
P2={5:((259,133.5),(305,158.5),(351,179.5),(490,251)),
    20:((259,48.5),(305,53),(351,58)),
    200:((259,41.5),(305,43.5),(351,46),(490,52.5))}
# L, x, middle, high-E end, low-E end in native Fig4 image pixels.
# Filled symbols, from panel a ONLY. These points are already T/RH-normalized.
P4=((5,70.3,100.6,75,126),(10,80,166.5,140,193),(15,90,186,169,203),
    (20,99.5,193,174,212),(40,138.5,204.2,170,238),(45,148,221.5,212,232),
    (75,206.1,194.9,176,214),(100,255,230.7,207,255),(150,351.7,221.3,197,245),
    (200,448.6,179.3,135,224))
def tables():
    f=io.StringIO();w=csv.writer(f,lineterminator='\n');w.writerow('run_id thickness_m Ts_plot_K E_gross_mm_h J_gross_kg_m2_s x_pixel y_pixel'.split())
    for z,pts in P3.items():
        for i,(x,y) in enumerate(pts,1):
            t=255+(x-66)*20/416;e=(275-y)*.7/263
            w.writerow([f'C07-F3-L{z}-{i}',f'{z*.001:.3f}',f'{t:.2f}',f'{e:.4f}',f'{e*917/3600000:.9f}',x,y])
    fig3=f.getvalue();f=io.StringIO();w=csv.writer(f,lineterminator='\n');w.writerow('group_id thickness_m E_norm_gross_mm_h E_norm_low_mm_h E_norm_high_mm_h x_px y_px bar_top_px bar_bot_px'.split())
    for z,x,y,top,bot in P4:
        w.writerow([f'C07-F4a-L{z}',f'{z*.001:.3f}',*[f'{(280-k)/236:.3f}'for k in (y,bot,top)],x,y,top,bot])
    fig4=f.getvalue();f=io.StringIO();w=csv.writer(f,lineterminator='\n');w.writerow('curve_id thickness_m t_plotted_s normalized_gross_mass loss_fraction x_px y_px'.split())
    for z,centers in P2.items():
        for x,y in centers:
            frac=(y-29)*.025/(283-29)
            w.writerow([f'C07-F2-z{z}',f'{z*.001:.3f}',round((x-75)*90/(490-75)*60),f'{1-frac:.5f}',f'{frac:.5f}',x,y])
    return {'chevrier-jsc-fig3.csv':fig3,'chevrier-jsc-fig4.csv':fig4,'chevrier-jsc-fig2-curve.csv':f.getvalue()}
def verify_pdf(path):
    import fitz
    from PIL import Image
    path=pathlib.Path(path);assert hashlib.sha256(path.read_bytes()).hexdigest()==PDF_SHA
    with fitz.open(str(path)) as d:
        imgs=[]
        for pg,idx,wh in [(1,4,(499,340)),(2,6,(498,692)),(1,3,(499,336))]:
            assert any(row[0]==idx and row[2:4]==wh for row in d[pg].get_images())
            pix=fitz.Pixmap(d,idx);imgs.append(Image.frombytes('L' if pix.n==1 else 'RGB',wh,pix.samples).convert('RGB'))
    # Verify both the primary marker families and the absence of additional
    # separable full disks past the temperature cut; no regression-line pixels.
    im=imgs[0];pix=im.load();seen={};disk=[(x,y) for x in range(-2,3) for y in range(-2,3) if x*x+y*y<=6]
    for L,ref in P3.items():
        def accept(rgb):
            r,g,b=rgb
            return ((r<56 and g<58 and 54<b<190 and b-r>45 and b-g>48) if L==5
                    else (76<r<200 and g<69 and 70<b<198 and r-g>47 and b-g>53 and abs(b-r)<65))
        cells=set()
        for x in range(254,482): # Ts >=264 K; first full-pixel x=254
            for y in range(16,275):
                if accept(pix[x,y]) and sum(accept(pix[x+dx,y+dy]) for dx,dy in disk)>=14:cells.add((x,y))
        # All full-color marker neighborhoods must be close to one read center.
        assert all(min((cx-x)**2+(cy-y)**2 for cx,cy in ref)<18 for x,y in cells)
        assert all(min((cx-x)**2+(cy-y)**2 for x,y in cells)<2 for cx,cy in ref)
    for pts in P2.values():
        for x,y in pts:assert max(imgs[2].getpixel((round(x),round(y))))<85
    for z,x,y,yt,yb in P4:
        r,g,b=imgs[1].getpixel((round(x),round(y)));assert b-max(r,g)>40 and max(r,g)<110
        assert yt<y<yb
if __name__=='__main__':
    if '--pdf' in sys.argv:verify_pdf(sys.argv[sys.argv.index('--pdf')+1])
    for name,value in tables().items():
        if '--check' in sys.argv:assert (HERE/name).read_text()==value
        else:(HERE/name).write_text(value)
    print('Chevrier 2007 independent-lab Fig3: 9 raw point centers; Fig4a: 10 normalized whole-column groups (not 19 independent replicates).')
