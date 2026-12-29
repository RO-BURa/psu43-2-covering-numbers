def count_ref(M,ref,job):
    """classes, sign, constant of a counting inequality sign*(chosen members of the classes - constant) >= 0:
    ref = ('T',) at most T core members, ('lo',t) / ('hi',t) the bounds of the box for class t"""
    if ref[0]=='T':
        assert not job.get('noT'); return [t for t in M.core],-1,job['T']
    lo,hi=job['box'][ref[1]]; return ([ref[1]],1,lo) if ref[0]=='lo' else ([ref[1]],-1,hi)
