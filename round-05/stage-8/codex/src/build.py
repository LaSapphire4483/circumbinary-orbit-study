import subprocess,sys
subprocess.run([sys.executable,'src/coeff.py'],check=True)
for n in [4,15]:
    subprocess.run(['gcc','-Wall','-Wextra','-O3','-march=native','-fno-math-errno','-ffp-contract=off','-fPIC','-shared','-DARMS='+str(n),'src/map.c','-o',f'src/map{n}.so','-lm'],check=True)
