from qpanel import *
import modernbench,modern,certarena
def warm():
    return [modern.preparepy(),certarena.preparepy()]
if __name__=='__main__':
    modernbench.preparepy=warm
    modernbench.run(sys.argv[1])
