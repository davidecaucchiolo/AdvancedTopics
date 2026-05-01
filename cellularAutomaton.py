import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation

n=100

class Cell:
    def __init__(self,g,f):
        self.g=g
        self.f=f


grid= [[Cell(1.,0.) for j in range(n)] for i in range(n)]
grid[50][49]=Cell(0.,1.)

def wrapBoundary(i,n):
    #Periodic Boundary Conditions
    return i%n

def generateNeighbours(i,j,n):
    lim_min=-1
    lim_max=+1
    for di in range(lim_min, lim_max+1):
        for dj in range(lim_min, lim_max+1):
            if di!=0 or dj!=0:
                yield (di,dj),wrapBoundary(i+di,n), wrapBoundary(j+dj,n)

alpha=.1 #characteristic burning time (memory-loss model: is time-independent)
c_w1=.7
sigma_w1=.5
e=.6

def W(dx,dy):
    rho=(dx**2+dy**2)**.5
    W1= c_w1*np.exp(-rho/(2*sigma_w1**2) * (1+e*dy/rho))
    return W1

def updateCell(grid,i,j):
    oldCell=grid[i][j]
    n=len(grid)
    ret=Cell(oldCell.g, oldCell.f-alpha*oldCell.f)
    for relCoords,ci,cj in generateNeighbours(i,j,n):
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
    return ret


def nextGrid(oldGrid):
    n=len(oldGrid)
    newGrid=[[updateCell(oldGrid,i,j) for j in range(n)] for i in range(n)]
    return newGrid

allGrids=[grid]
for t in range(1,52):
    print("t = ",t)
    allGrids.append(nextGrid(allGrids[-1]))
    
def colorGrid(grid):
    n=len(grid)
    return [[(int(grid[i][j].f*255), int(grid[i][j].g*255), 0) for j in range(n)] for i in range(n)]

iCurrentFrame=-1
def next_frame():
    global iCurrentFrame
    iCurrentFrame+=1
    iCurrentFrame%=len(allGrids)
    return colorGrid(allGrids[iCurrentFrame])

fig, ax = plt.subplots()

pixels = next_frame()
im = ax.imshow(pixels, animated=True)

ax.axis('off')  

def update(_):
    pixels = next_frame()
    im.set_array(pixels)
    return [im]

ani = animation.FuncAnimation(
    fig,
    update,
    frames=len(allGrids)-1,
    interval=200,
    blit=True
)

plt.show()

def showSingleFrame(i):
    fig, ax = plt.subplots()
    pixels = colorGrid(allGrids[i])
    im = ax.imshow(pixels, animated=True)
    plt.title("t = "+str(i), fontsize="30")
    plt.tight_layout()

    ax.axis('off')  
    plt.show()

showSingleFrame(10)
showSingleFrame(30)
showSingleFrame(50)


