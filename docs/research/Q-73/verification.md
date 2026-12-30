# Post-patch numerical audit

Final exact SHA256 experiment.py 6cc52eb70f57e9248abe28f44f2bd82f69f9d32b6ec34380c005369828e3b49f; results.json 33d2c78b28bf947fcc3d3c958e5333b6a1ee6443009c75d732eb5dc83127b836; spatial.npz e4ae6e2dc24136a6999dec05cdbcc10d2995f2a17a6928c4522fd143fce8ec1f.

Independent-formula reconstruction from all nine actual archive initial/final arrays: U=(cp−R)Tσ+KE, G via pressure-integrated mean z in longdouble, axial r×σu separate direct formula. Endpoint relative mass≤1.032e−15,total E≤1.473e−16,separate layer work≤2.563e−16,signed discrete J accounting≤1.705e−18. Initial rest common absolute interface span≤1.142e−11m, Pi exactly constant.

Distinct actual 1280 heldout upper y*z perturbation .003 with upper278K,1200s dt25: maxwind .02360397m/s, final RMS low/high .00799173/.00941442, all1280 meaningful active multi-edge, interface shifts−.185826…+.503350m, mass2.802e−15/E2.169e−15/layer2.282e−15, local E3.577e−7. Internal pressure-gradient angular term1.94279e20 vs terrain−1.21197e20 confirms axial deficiency; signed arithmetic not physical. Invalid dt−1/nan/1e9 and radial momentum all four reject.

Separate coordinator audit [root-qa.py](root-qa.py) / [root-qa.json](root-qa.json) independently exposes nonzero numerical internal angular torque on an actual flat sphere. GO only for finite mass/energy and moving-interface multi-edge research, NO-GO for production axial dynamics or live IX.
