"""Supplementary four-second readout using the frozen auditing and statistics code."""
import panostats
source = panostats.load
def read(label):
    p,meta,ms,seeds,rows=source(label)
    assert p['seconds']==30.
    return dict(p,seconds=4.),meta,ms,seeds,rows
if __name__=='__main__':
    panostats.load=read
    panostats.write=lambda label,rows:panostats_write(label.replace('panolong-','panofour-'),rows)
    from analysis import write as panostats_write
    panostats.summary('panolong')
