# BANSHEE

Bayesian Networks (BNs) are probabilistic, graphical models for representing complex dependency structures. They have many applications in science and engineering. Their particularly powerful variant – Non-Parametric BNs – are  implemented as a Matlab toolbox and an open-access scriptable code, in the form of a Python-based package.

This repository contains:
* PyBanshee a Python-based open source of the MATLAB toolbox.
  
The supporting SoftwareX paper for PyBanhsee, _PyBanshee version (1.0): A Python implementation of the MATLAB toolbox BANSHEE for Non-Parametric Bayesian Networks with updated features_, can be found at https://doi.org/10.1016/j.softx.2022.101279 

These codes are an update of the original version supporting SoftwareX paper: https://doi.org/10.1016/j.softx.2020.100588. The latest version of MATLAB BANSHEE (v1.3) supprting SoftwareX papper can be found at https://doi.org/10.1016/j.softx.2023.101479

The packages allows for quantifying the BN, validating the underlying assumptions of the model, visualizing the network and its corresponding rank correlation matrix, sampling and finally making inference with a BN based on existing or new evidence. MATLAB BANSHEE v1.3 and Py_BANSHEE have the same features.

# PyBanshee

PyBanshee  is a Python-based open source of the MATLAB toolbox [BANSHEE](https://doi.org/10.1016/j.softx.2020.100588). 

## Installation and updating
Use the package manager [pip](https://pip.pypa.io/en/stable/) to install last stable version of the package. 

```bash
pip install py-banshee
```

Dependencies are listed in `setup.py`. Note in particular that the dependency graphviz requires additional additional setup outside of your Python environment, described on the [graphviz documentation page]https://graphviz.readthedocs.io/en/stable/#installation) (see `graphviz_error.txt` for illustration of error Windows OS solution).

If you are looking for the latest updates, consider installation directly from source (instead of `pip install`):
```
git clone https://github.com/mike-mendoza/py_banshee.git
cd py_banshee
python setup.py install
```

## Usage
Features:
* py_banshee.rankcorr.bn_rankcorr  --> Create a Bayesian Network rank correlation matrix 
* py_banshee.bn_plot.bn_visualize    --> Visualize the structure of a defined Bayesian Network
* py_banshee.copula_test.cvm_statistic      --> Goodness-of-fit test for copulas
* py_banshee.d_cal.gaussian_distance  --> Measure the distance between Gaussian densities
* py_banshee.sample_bn.generate_samples  --> Make samples using the defined Bayesian Network
* py_banshee.sample_bn.sample_base_conditioning --> Make samples based conditioning on intervals
* py_banshee.prediction.inference  --> Make predictions using a non-parametric Bayesian Network
* py_banshee.prediction.conditional_margins_hist  --> Visualize the un-conditional and conditional marginal histograms
* Mixed marginal inference supports empirical data, scipy continuous distributions, scipy discrete distributions, and custom scipy distribution objects.

#### Demo of some of the features:

See `examples/example_4.py` for a small mixed-marginal example with six variables.

```python
import scipy.stats as st
from py_banshee.prediction import inference

custom_count = st.rv_discrete(
    name="custom_count",
    values=([0, 1, 2, 3], [0.10, 0.20, 0.50, 0.20]),
)

distributions = [
    custom_count,   # custom scipy discrete object
    "normal",       # alias for scipy.stats.norm
    "empirical",    # use the matching column in DATA
    "poisson",      # scipy discrete distribution
    "norm",
    None,           # also means empirical
]
parameters = [
    [],
    [100, 15],
    [],
    [4],
    [0, 1],
    [],
]

F = inference(
    nodes=[0, 2],
    values=[[2, 15]],
    r=r,
    data=data,
    sample_size=5000,
    empirical_data=False,
    distributions=distributions,
    parameters=parameters,
    output="full",
)
```
## Contributing
Pull requests are welcome. For major changes, please open an issue first to discuss what you would like to change.

## License
[GNU](https://choosealicense.com/licenses/gpl-3.0/)
