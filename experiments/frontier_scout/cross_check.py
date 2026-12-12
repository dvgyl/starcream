import time
import ns_eos, ns_replay
for args in [(0.176, 3.5, 2.7, []), (0.176, 2.0, 2.7, [(2.0, 60)]), (0.176, 3.5, 2.7, [(40, 150)])]:
    t = time.time(); a = ns_replay.summarize(ns_replay.ReplayEOS(*args)); t1 = time.time() - t
    b = ns_eos.summarize(ns_eos.EOS(*args))
    print(args, "replay:", [round(x, 4) for x in a], f"{t1:.1f}s", "scipy:", round(b['Mmax'], 4), [round(x, 4) for x in b[1.4]])
