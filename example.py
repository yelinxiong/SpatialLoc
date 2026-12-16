import numpy as np
import pandas as pd
import spatialloc as tool

def demo():
    cells = np.full((5,5), 42)
    nuclei = np.zeros_like(cells)
    nuclei[2,2] = 1
    image = np.full(cells.shape, 4.)
    image[1:-1,1:-1] = 2
    return tool.quantify(cells,nuclei,image,4)

if __name__ == '__main__':
    print(demo().to_string(index=False))
