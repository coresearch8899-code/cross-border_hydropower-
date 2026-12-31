"""Downloads the six EPPO tables to raw/eppo/ and compares them with the versions used in the paper."""
import os,hashlib,requests
R=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/raw/eppo/';os.makedirs(R,exist_ok=True)
U='https://www.eppo.go.th/wp-content/uploads/2026/04/'     # links from https://www.eppo.go.th/energy-statistics/electricity-statistic/ on 27 December 2026
F={'T05_02_01.xls':'69fd657050439d81cbe5cdd80346faa2aa712bc07a1139e89b312e57c2553732',
   'T05_02_01-1.xls':'db42d7e61dadae7ce17271d8b39775b635f338aa3051dc79ea30c68ae76b1530',
   'T05_02_02.xls':'cc73042fb1db1842b24a22721e5986e5815fc8543dcfbab8632ed9ad49fbc34e',
   'T05_02_02-1.xls':'1134c5f82b2d5a77f2ffaca3da0bed5745680dd01769759c1558f063b641cf0a',
   'T05_05_01.xls':'a98b339b6b82ae06404a83da4cb9ae68c0ac0e5360d33329ae64f920ed98a0ae',
   'T05_05_02.xls':'8cc6013dd681bb5b3a51a99a5e4c51705f44fcca5ae178c48c6cdfa51da90e02'}
for f,h in F.items():
    r=requests.get(U+f,timeout=60);r.raise_for_status();open(R+f,'wb').write(r.content)
    print(f,'same as used in the paper' if hashlib.sha256(r.content).hexdigest()==h else 'NEWER VERSION: EPPO has updated the file, results may change')
