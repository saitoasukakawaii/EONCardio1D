import numpy as np
from adios2 import Stream


if __name__ == '__main__':
	with Stream("results/aortic_arch_I_Results.bp", "r") as s:
		for _ in s.steps():
			print(f"Current step is {s.current_step()}")
			time = s.read("time")
			print(f"current time is {time} of type {type(time)}")
