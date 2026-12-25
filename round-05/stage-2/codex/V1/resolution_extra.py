"""Post hoc step checks at the other two common pilot indices. Exclude from scoring."""
from direct import run,Pool,Path,time
if __name__=='__main__':
    assert len(list(Path('direct').glob('*_125.npz')))==16
    stop=int(Path('start.utc').read_text())+1080
    print('Extra step checks at 7 and 15 after full primary scores',time.time(),flush=True)
    if stop-time.time()>240:
        with Pool(2) as workers:
            print(workers.map(run,[(i,62.5,stop) for i in [7,15]]))
    print('End',time.time())
