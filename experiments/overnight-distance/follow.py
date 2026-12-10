"""Post-hoc projection controls on the same fresh matrices and seeds as G."""
from night import META, batch, grid
if __name__ == '__main__':
    names = sorted(n for n in META if n.startswith('fresh'))
    assert len(names) == 20
    batch('Follow', grid('Follow', names, ['inter:2:4:1','vote:3:3:4:50','random:3:3:4:50','full:3','full:2','rwAuto'], 3, 10, 6400))
