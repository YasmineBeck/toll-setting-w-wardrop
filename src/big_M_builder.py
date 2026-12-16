##################################################################
# This file is part of the code used for the computational study #
# in the paper                                                   #
#                                                                #
#  "Toll Setting with Robust Wardrop Equilibrium Conditions      #
#   Under Budgeted Uncertainty"                                  #
#                                                                #
# by Yasmine Beck, Martine Labbé, and Martin Schmidt (2026).     #
##################################################################

# Global imports
import networkx as nx

class BigMBuilder:
    """
    Determine sufficiently large big-M constants for the MINLP
    reformulation of the toll-setting problem with linear costs.
    """
    def __init__(self, transport_network, demand_network,
                 od_pairs, toll_bounds):
        self.trans_net = transport_network
        self.dem_net = demand_network
        self.od_pairs = od_pairs
        self.toll_bounds = toll_bounds

    def get_flow_bounds(self):
        # Determine upper bounds on the arc and commodity flows.
        self.com_flow_bounds = {}
        bound = 0
        for od_pair in self.od_pairs:
            demand = self.dem_net.edges[od_pair]['demand']
            self.com_flow_bounds[od_pair] = demand
            bound += demand
        self.arc_flow_bound = bound
        return self.arc_flow_bound, self.com_flow_bounds
            
    def get_min_cost_bounds(self):
        # Determine upper bounds on the minimum travel costs.
        self.min_cost_bounds = {}
        for pair in self.od_pairs:
            orig = pair[0]
            dest = pair[1]
            for node in self.trans_net:
                if node == dest:
                    # The upper bound on the minimum travel costs from
                    # the destination to the destination is 0.
                    self.min_cost_bounds[pair, node] = 0.0
                else:
                    # Determine a shortest path between the current node
                    # and the destination to compute an upper bound.
                    path = nx.shortest_path(
                        self.trans_net,
                        source=node,
                        target=dest,
                        weight='fixedCost'
                    )
                    paths = [path]
                        
                    # Determine upper bound on the costs for each path.
                    path_costs = []
                    for path in map(nx.utils.pairwise, paths):
                        path_cost = 0
                        for arc in path:
                            head = arc[0]
                            tail = arc[1]
                            parallel_arc_costs = []
                            
                            # If there are parallel arcs, take the one
                            # with the smallest upper bound on the costs.
                            for key in self.trans_net[head][tail]:
                                edge = (head, tail, key)
                                fix_cost\
                                    = self.trans_net.edges[edge]['fixedCost']
                                var_cost\
                                    = self.trans_net.edges[edge]['variableCost']
                                cost = (var_cost*self.arc_flow_bound
                                        + fix_cost)                                
                                if edge in self.toll_bounds:
                                    cost += self.toll_bounds[edge]
                                parallel_arc_costs.append(cost)
                            path_cost += min(parallel_arc_costs)
                        path_costs.append(path_cost)
                    self.min_cost_bounds[pair, node] = min(path_costs)

    def get_big_M(self):
        # Compute big-M constants for the linearization of the constraints
        # modeling Wardrop's second principle.
        self.big_M = {}
        for arc in self.trans_net.edges:
            tail = arc[1]
            fix_cost = self.trans_net.edges[arc]['fixedCost']
            var_cost = self.trans_net.edges[arc]['variableCost']
            costs = var_cost*self.arc_flow_bound + fix_cost
            if arc in self.toll_bounds:
                costs += self.toll_bounds[arc]
            for pair in self.od_pairs:
                self.big_M[pair, arc]\
                    = costs + self.min_cost_bounds[pair, tail]
                
    def build(self):
        # Determine all variable bounds and compute big-M constants.
        self.get_flow_bounds()
        self.get_min_cost_bounds()
        self.get_big_M()
        return (self.com_flow_bounds, self.arc_flow_bound,
                self.min_cost_bounds, self.big_M)
        
