"""Record the path selected by the live CPU beam, including a failed last frontier."""

import numpy as np


class BeamTrace:
    def __init__(self, columns, rows, start, initial_word=0):
        self.columns = columns
        self.rows = rows
        self.start = int(start)
        self.initial_word = initial_word
        self.parents = []
        self.actions = []
        self.layers = [{"depth": 0, "retained": 1, "sample": [hex(initial_word)]}]
        self.data = None

    def retain(self, parents, actions, left, right, generated, eligible):
        self.parents.append(parents.astype(np.uint32))
        self.actions.append(actions.astype(np.uint8))
        words = [hex(self.initial_word ^ int(lo) ^ (int(hi) << self.rows))
                 for lo, hi in zip(left[:8], right[:8])]
        self.layers.append({"depth": len(self.parents), "generated": generated,
                            "eligible": eligible, "retained": len(parents), "sample": words})

    def finish(self, status, index=0, last_action=None, generated=None):
        moves = []
        for parents, actions in reversed(list(zip(self.parents, self.actions))):
            moves.append(int(actions[index]))
            index = int(parents[index])
        moves.reverse()
        if last_action is not None:
            moves.append(int(last_action))
        syndrome, word = self.start, self.initial_word
        path = [{"word": hex(word), "syndrome": hex(syndrome), "move": None}]
        for coordinate in moves:
            word ^= 1 << coordinate
            syndrome ^= int(self.columns[coordinate])
            path.append({"word": hex(word), "syndrome": hex(syndrome), "move": coordinate + 1})
        self.data = {"rows": self.rows, "n": len(self.columns), "path": path, "status": status,
                     "layers": self.layers, "last_generated": generated}
