"""A minimal text progress bar used by the long-running tensor calculations."""


class DiscreteProgressBar():

    def __init__(self, total_steps, text="Progress: "):

        #stats
        self.total_steps = total_steps
        self.current_step    = 0
        self.percent = 0

        #visuals
        self.bar = None
        self.text = text

        self.update()

    def display(self):

        print(f"\r{self.bar}{self.percent}%", end="", flush=True)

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
