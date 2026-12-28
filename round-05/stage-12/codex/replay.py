from run import *
def check():
    subprocess.run(['sh',P/'compile.sh','-fPIC','-shared','-I',P,'src/replay.c','-o','src/replay.so'],check=True)
    lib=ct.CDLL(str(Path('src/replay.so').resolve()))
    v=ct.c_void_p
    f=lib.replay12;f.argtypes=[v,ct.c_int,ct.c_int,v,v,v,v];f.restype=ct.c_int
    buf=np.fromfile(cache/'1300.cells',dtype='u1')
    assert hashlib.sha256(buf).hexdigest()==hashes[0][:64]
    for n in [96000,128000]:
        for arm,name in enumerate(['control','P','K']):
            out=np.zeros((65,4));out[0]=start[3]
            assert f(buf.ctypes.data,n,arm,A.ctypes.data,B.ctypes.data,C.ctypes.data,out.ctypes.data)==0
            with np.load(Path('data')/f'{name}_{n}.npz') as z:
                assert np.array_equal(out[1:],z['dense'][0,:,:,0])
            print(name,n,'64 exact samples')
if __name__=='__main__':check()
