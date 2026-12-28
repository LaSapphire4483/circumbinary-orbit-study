from run import *
import csv
def check():
    compile_all()
    for ext in (0,1):
        fn=ct.CDLL(str(Path(f'src/run{ext}.so').resolve())).probe12
        fn.argtypes=[ct.c_void_p,ct.c_int,ct.c_double,ct.c_int,ct.c_void_p];fn.restype=None
        last=None;count=0
        for row in list(csv.reader((P/'probes.csv').open()))[1:]:
            seg,n,i,c,*vals=row
            if last!=seg:
                buf=np.fromfile(cache/f'{seg}.cells',dtype='u1')
                assert hashlib.sha256(buf).hexdigest()==hashes[int(seg)-1300][:64];last=seg
            out=np.zeros(12)
            fn(buf.ctypes.data,int(i),float(c),int(n),out.ctypes.data)
            assert out.tobytes()==np.array([float.fromhex(x)for x in vals]).tobytes();count+=1
        assert count==336;print('passed',count,'background probes',ext)
if __name__=='__main__':check()
