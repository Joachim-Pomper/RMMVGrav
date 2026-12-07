# Copyright (C) 2026 Joachim Pomper
# SPDX-License-Identifier: MIT
"""A minimal text progress bar used by the long-running tensor calculations."""


class DiscreteProgressBar():
    """Text progress bar printed on a single line; ends with a newline when complete.

    With ``enabled=False`` nothing is printed.
    """

    def __init__(self, total_steps, text="Progress: ", enabled=True):

        #stats
        self.total_steps = total_steps
        self.current_step    = 0
        self.percent = 0

        #visuals
        self.bar = None
        self.text = text
        self.enabled = enabled

        self.update()

    def display(self):

        if not self.enabled:
            return

        end = "\n" if self.current_step >= self.total_steps else ""
        print(f"\r{self.bar}{self.percent}%", end=end, flush=True)

        return
        
    def update(self):

        idx = self.current_step
        self.percent = round((idx / self.total_steps)*100.)
        self.bar =  self.text+"["+"#" * idx + "-" * (self.total_steps - idx)+"] "

        self.display()

        return
        
    def progress(self):

        self.current_step += 1
        self.update()

        return
