from exact_outer import test
def eight(q,h):test(12288,[0,3,5,6,8,11,13,14],[20,20,20,2,1,1,-2,1],[0]*8,q,h)
if __name__=='__main__':
    eight('.221283',1)
    eight('.22128308380',1)
    eight('.22128308381',None)
