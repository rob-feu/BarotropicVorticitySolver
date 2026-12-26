import numpy as np
import matplotlib as plt


def parseFile(filePath):
    varVal = {}
    nx, ny, dx, dy, nt, dt = None, None, None, None, None, None

    with open(filePath) as f:
        currentVar = None
        

        for idx, raw in enumerate(f):
            line = raw.strip()
            if not line:
                continue
            elif line.startswith('#'):
                cleanedLine = line.lstrip('#').strip()
                if not cleanedLine:
                    continue
                if idx == 0:
                    gridProp = dict(item.split("=") for item in cleanedLine.split())
                    nx = int(gridProp['nx'])
                    ny = int(gridProp['ny'])
                    dx = float(gridProp['dx'])
                    dy = float(gridProp['dy'])
                    nt = int(gridProp['nt'])
                    dt = float(gridProp['dt'])
                else:
                    currentVar = cleanedLine
                    varVal.setdefault(currentVar, []) 
            elif currentVar is None:
                raise ValueError('The input file is not formatted correctly. Each variable value list should have a commented line with its variable name')
            else:
                varVal[currentVar].append(np.fromstring(line, sep=';'))

    fields = {}
    for varName, val in varVal.items():
        arr = np.atleast_2d(np.vstack(val))
        if arr.shape[1] != nx * ny:
            raise ValueError(f"{varName}: expected {nx * ny} columns, got {arr.shape[1]}")
        fields[varName] = np.flip(arr.reshape(-1, ny, nx), axis=1) # Reshape (nt, nx*ny) to (nt, ny, nx) 

    x = np.arange(nx) * dx
    y = np.arange(ny) * dy
    t = np.arange(nt) * dt

    return x, y, t, fields