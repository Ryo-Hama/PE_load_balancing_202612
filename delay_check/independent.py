from certify import bound
from fractions import Fraction as F
from multiprocessing import Pool
def cell(i):
 return 17*bound(16,3,14,i,17849,24071)
if __name__=='__main__':
 with Pool(2) as pool:B=pool.map(cell,[0,1])
 print(B,flush=True)
 assert min(B)==F(open('more').readlines()[-1].split()[-1])
 print('exact match')
