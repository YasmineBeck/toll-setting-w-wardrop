# Data

## Instance Format  
The instances that were used in the computational study of [the paper](https://optimization-online.org/?p=26949) are included in this directory. All instances are based on the well-known Sioux Falls network, whose data is publicly available in the [Transportation Networks repository](https://github.com/bstabler/TransportationNetworks). Further details on the original data and its format can be found there. We consider the full Sioux Falls network (directory `sioux-falls-full`), consisting of 24 nodes and 76 arcs, as well as a subnetwork referred to as "Sioux Falls East" (directory `sioux-falls-east`), consisting of 12 nodes and 36 arcs. In the following, we briefly describe how the original data was adapted to our setting. A detailed description of the generation of the instances can be found in Section 5.1 of [the paper](https://optimization-online.org/?p=26949).  

Each instance consists of four files: a transport network, a demand network, toll data, and an uncertainty parameterization. The transport and demand networks are given as gml-files that can be read using the Python package `networkx`, whereas the toll data and the uncertainty parameterization are given as Python dictionaries in json-files. Arcs are identified by tuples `(i, j, key)`, where `i` and `j` are the start and end node of the arc and `key` distinguishes parallel arcs.  

**Transport Network**  
For each arc, the transport network specifies the fixed costs (`fixedCost`, i.e., the free-flow time $c^{\text{fix}}_a$), the coefficient of the flow-dependent costs (`variableCost`), and the capacity (`capacity`, $u_a$). We consider the affine-linear travel costs

$$c_a(f_a; \tau_a) = c^{\text{fix}}_a \left( 1 + 1.5 \frac{f_a}{u_a} \right) + \tau_a,$$

which are obtained by linearizing the BPR function provided with the original data. Hence, the coefficient of the flow-dependent costs is given by $1.5 c^{\text{fix}}_a / u_a$. Note that the original Sioux Falls data does not include toll arcs. When converting an arc into a toll arc, we halve its free-flow time $c^{\text{fix}}_a$, which affects both cost coefficients. This procedure is commonly adopted in the toll-setting literature. As we consider instances with different numbers of toll arcs, and the toll arcs are chosen based on the selected OD pairs, the transport network differs across instances. Therefore, a separate transport network file is provided for each instance.  

**Demand Network**  
The demand network contains an arc for each OD pair and specifies its travel demand (`demand`). The OD pairs are selected randomly among all OD pairs of the original network whose shortest path (w.r.t. the fixed costs) consists of at least three arcs. The resulting sets of OD pairs are nested, i.e., the set of OD pairs of an instance is contained in the set of OD pairs of every instance with more OD pairs in the same network.  

**Toll Data**  
The toll data contains the toll arcs as keys and the upper bounds on their tolls as values. All remaining arcs are toll-free. The toll arcs are chosen based on the number of shortest paths traversing them (2/3 of the toll arcs) and randomly (1/3 of the toll arcs). If an arc is a toll arc, its reversed arc is a toll arc as well. The upper bound on the toll of an arc is given by its original fixed costs, i.e., before they are halved.  

**Uncertainty Parameterization**  
The uncertainty parameterization contains the robustness parameter $\Gamma$ of each OD pair (`Gamma`) and the maximum deviation $\Delta c_a$ of the travel costs of each arc (`maxDeviations`). The maximum deviations are uniformly distributed random integer values in the interval $[0.5 c^{\text{fix}}_a, 2 c^{\text{fix}}_a]$ and are the same for all OD pairs. The value of $\Gamma$ is a uniformly distributed random integer value in the interval $[0, 0.5 |A|]$, where $A$ denotes the set of arcs of the network, and may differ across OD pairs.  

## File Names  
The demand networks are stored in the directory of the respective network, whereas the remaining files are stored in a subdirectory for each number of toll arcs. For example, the "Sioux Falls East" instance with 4 OD pairs and 4 toll arcs consists of the files

```
sioux-falls-east/SiouxFallsEast_trips_4OD.gml
sioux-falls-east/4-toll-arcs/SiouxFallsEast_4OD_net.gml
sioux-falls-east/4-toll-arcs/SiouxFallsEast_tolls_4OD.json
sioux-falls-east/4-toll-arcs/SiouxFallsEast_uncertainty_4OD.json
```

For the "Sioux Falls East" network, we consider 4 to 10 OD pairs and 4, 6, 8, or 10 toll arcs. For the full Sioux Falls network, we consider 5 or 10 OD pairs and 4 or 8 toll arcs.  

The files `SiouxFallsEast_net.gml` and `SiouxFallsEast_trips.gml` contain the "Sioux Falls East" network without tolls and with all OD pairs.  
