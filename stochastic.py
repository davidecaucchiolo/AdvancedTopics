import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec


n1=200

class Cell:
    def __init__(self,g,f):
        self.g=g
        self.f=f



def wrapBoundary(i,n):
    return i%n

def generateNeighbours(i,j,n1,n2):
    lim_min=-1
    lim_max=+1
    for di in range(lim_min, lim_max+1):
        for dj in range(lim_min, lim_max+1):
            if di!=0 or dj!=0:
                yield (di,dj),wrapBoundary(i+di,n1), wrapBoundary(j+dj,n2)

alpha=0.2 #characteristic burning time (memory-loss model: is time-independent)
c_w1=.8
sigma_w1=1.
e=.0

def W(dx,dy):
    rho=(dx**2+dy**2)**.5
    W1= c_w1*np.exp(-rho/(2*sigma_w1**2) * (1+e*dy/rho))
    return W1

def updateCell(grid,i,j):
    oldCell=grid[i][j]
    n1=len(grid)
    n2=len(grid[0])
    ret=Cell(oldCell.g*(1-startCoeff), oldCell.f-alpha*oldCell.f + oldCell.g)
    if oldCell.g>0. or oldCell.f>0.:
        for relCoords,ci,cj in generateNeighbours(i,j,n1,n2):
            neighCell=grid[ci][cj]
            variation=oldCell.g*W(*relCoords)*neighCell.f
            ret.f+= variation
            ret.g+= -variation
            if ret.f<0.:
                ret.f=0.
            if ret.f>1.:
                ret.f=1.
            if ret.g<0.:
                ret.g=0.
            if ret.g>1.:
                ret.g=1.
    gVal=np.random.rand()<=ret.g
    fVal=np.random.rand()<=ret.f if gVal==0. else 0.
    return Cell(gVal, fVal)

def updateCellWithWater(grid,i,j):
    oldCell=grid[i][j]
    n1=len(grid)
    n2=len(grid[0])
    return Cell(oldCell.g,0.)



def nextGrid(oldGrid):
    n1=len(oldGrid)
    n2=len(oldGrid[0])
    global waterCount
    waterCount-=1
    isWater=(waterCount<=0)
    if isWater:
        waterCount=int(np.random.normal(10,2))
        return True, [[updateCellWithWater(oldGrid,i,j) for j in range(n2)] for i in range(n1)]
    else:
        return False, [[updateCell(oldGrid,i,j) for j in range(n2)] for i in range(n1)]

    
def colorGrid( grid):
    n1=len(grid)
    n2=len(grid[0])
    return [[(0, int(grid[i][j].g*255), 0) for j in range(n2)] for i in range(n1)]


def next_frame(t):
    global grid
    print("t = ",t)
    oldGrid=grid
    isWater, grid=nextGrid(oldGrid)

def initiate():
    global grid, startCoeff, waterCount
    grid=[[Cell(1.,0.) for j in range (n2)] for i in range (n1)]
    startCoeff=1./(n1*30)
    waterCount=int(np.random.normal(10,2))

for _n2 in (10,20,40,60,80,100):
    n2=_n2
    print("=================================================")
    print("n2 =",n2)
    initiate()
    for t in range(1,35):
        next_frame(t)
    pixels=colorGrid(grid)

    fig, ax=plt.subplots()
    im=ax.imshow(pixels)
    ax.axis('off')
    fig.set_size_inches(max((_n2*6)/200, .8), 6)
    fig.subplotpars.left=0.03
    fig.subplotpars.bottom=0.03
    fig.subplotpars.right=.97
    fig.subplotpars.top=.97
    plt.title("$n_1$ = {}".format(n2))
    plt.savefig("spots_n1_{}.pdf".format(n2))
    plt.show()
