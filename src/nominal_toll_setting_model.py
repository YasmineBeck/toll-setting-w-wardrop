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
import argparse
import gurobipy as gp
from gurobipy import GRB
import networkx as nx
import os
from time import time

# Local imports
from big_M_builder import BigMBuilder
from network_checker import NetworkChecker
from network_parser import NetworkParser
from toll_parser import TollParser


class TollSettingModel:
    """
    Class for solving the MINLP reformulation of the toll-setting
    problem with affine-linear cost functions.
    """
    def __init__(self, network_file, demand_file, toll_file, obj,
                 time_limit=3600, threads=4, vi1=True, vi2=True):
        self.obj = obj
        self.time_limit = time_limit
        self.threads = threads
        self.use_vi1 = vi1
        self.use_vi2 = vi2
        self.tol = 1e-08
        self.start_time = time()

        # Parse the network data.
        self.parse_networks(network_file, demand_file, toll_file)
        
        # Check network properties.
        checker = NetworkChecker(self.trans_net, self.od_pairs)
        checker.check_properties()
        
        # Compute variable bounds and big-M constants.
        builder = BigMBuilder(
            self.trans_net,
            self.dem_net,
            self.od_pairs,
            self.toll_bound
            )
        (self.com_flow_bound, self.arc_flow_bound,
         self.min_cost_bound, self.big_M) = builder.build()

        # Build the model.
        self.build()

    def parse_networks(self, network_file, demand_file, toll_file):
        """Parse the network data."""
        # Check if gml-files for the network exist and read graphs.
        # Otherwise, parse the network data from tntp-files.
        network_gml = network_file.replace('.tntp', '.gml')
        if demand_file is None:
            demand_file = network_file.replace('net', 'trips')
        demand_gml = demand_file.replace('.tntp', '.gml')
        if os.path.exists(network_gml) and os.path.exists(demand_gml):
            self.trans_net = nx.read_gml(network_gml, destringizer=int)
            self.dem_net = nx.read_gml(demand_gml, destringizer=int)
        else:
            parser = NetworkParser(network_file, demand_file)
            self.trans_net, self.dem_net = parser.parse()

        # Get all origin-destination pairs.
        self.od_pairs = [arc for arc in self.dem_net.edges]

        # Parse the toll data.
        toll_parser = TollParser(self.trans_net, toll_file)
        self.toll_bound = toll_parser.parse()

    def build(self):
        """Build the model."""
        self._determine_toll_arcs()
        self.model = gp.Model()
        self._build_variables()
        self._build_objective()
        self._build_constraints()

    def solve(self):
        """Solve the model."""
        if self.obj == 'rev':
            # Revenue maximization leads to nonconvexities.
            self.model.params.NonConvex = 2
        self.model.Params.TimeLimit = self.time_limit
        self.model.Params.Threads = self.threads
        self.model.optimize()

    def _determine_toll_arcs(self):
        """Determine the toll arcs of the network."""
        self.is_toll_arc = {}
        for arc in self.trans_net.edges:
            if arc in self.toll_bound:
                # The arc is a toll arc.
                self.is_toll_arc[arc] = True
            else:
                # The arc is toll-free.
                self.is_toll_arc[arc] = False

    def _build_variables(self):
        """Build the variables of the model."""
        # Build the variables for tolls.
        self.tolls = {}
        for arc in self.trans_net.edges:
            if self.is_toll_arc[arc]:
                self.tolls[arc] = self.model.addVar(
                    vtype=GRB.CONTINUOUS,
                    lb=0.0,
                    ub=self.toll_bound[arc],
                    name=f"toll_{arc}"
                )

        # Build arc flow variables.
        self.arc_flows = {}
        for arc in self.trans_net.edges:           
            self.arc_flows[arc] = self.model.addVar(
                vtype=GRB.CONTINUOUS,
                lb=0.0,
                ub=self.arc_flow_bound,
                name=f"flow_{arc}"
            )

        # Build commodity flow variables.
        self.com_flows = {}
        for pair in self.od_pairs:
            orig = pair[0]
            dest = pair[1]
            in_edges = self.trans_net.in_edges(nbunch=orig, keys=True)
            out_edges = self.trans_net.out_edges(nbunch=dest, keys=True)
            for arc in self.trans_net.edges:
                if arc not in in_edges and arc not in out_edges:
                    # An optimal solution cannot have flow on an incoming
                    # (outgoing) arc of the origin (destination) node.
                    self.com_flows[pair, arc] = self.model.addVar(
                        vtype=GRB.CONTINUOUS,
                        lb=0.0,
                        ub=self.com_flow_bound[pair],
                        name=f"comflow_{pair}_{arc}"
                    )

        # Build variables for the minimum travel costs.
        self.min_costs = {}
        for pair in self.od_pairs:
            dest = pair[1]
            for node in self.trans_net:
                if node != dest:
                    # Minimum travel costs at the destination node are 0.
                    self.min_costs[pair, node] = self.model.addVar(
                        vtype=GRB.CONTINUOUS,
                        lb=0.0,
                        ub=self.min_cost_bound[pair, node],
                        name=f"min_cost_{pair}_{node}"
                    )
                    
        # Build binary variables for linearization of complementarity.
        self.binary_vars = {}
        for pair in self.od_pairs:
            orig = pair[0]
            dest = pair[1]
            in_edges = self.trans_net.in_edges(nbunch=orig, keys=True)
            out_edges = self.trans_net.out_edges(nbunch=dest, keys=True)
            for arc in self.trans_net.edges:
                if arc not in in_edges and arc not in out_edges:
                    # No commodity flow on an (incoming) outgoing arc of the
                    # origin (destination) node, i.e., complementarity is
                    # trivially satisfied. No need for linearization.
                    self.binary_vars[pair, arc] = self.model.addVar(
                        vtype=GRB.BINARY,
                        name=f"binary_{pair}_{arc}"
                    )

    def _build_objective(self):
        """Build the objective function."""
        if self.obj == 'rev':
            # Revenue maximization
            objective =  gp.LinExpr()
            for arc in self.trans_net.edges:
                if self.is_toll_arc[arc]:
                    objective += self.tolls[arc]*self.arc_flows[arc]
            self.model.setObjective(objective, GRB.MAXIMIZE)
        elif self.obj == 'max':
            # Reduce worst-case congestion
            self.aux_var = self.model.addVar(
                vtype=GRB.CONTINUOUS,
                name='aux_var'
            )
            self.model.setObjective(self.aux_var, GRB.MINIMIZE)
            for arc in self.trans_net.edges:
                self.model.addConstr(
                    self.aux_var
                    >= (self.arc_flows[arc]/(self.trans_net.edges[arc]['capacity']
                                             + self.tol))
                )
        else:
            raise ValueError('Invalid option: Choose from "rev" or "max".')

    def _build_constraints(self):
        """Build the constraints of the model."""
        # Add constraints to couple arc and commodity flows.
        for arc in self.trans_net.edges:
            aggr_com_flows = gp.LinExpr()
            for pair in self.od_pairs:
                orig = pair[0]
                dest = pair[1]
                in_edges = self.trans_net.in_edges(nbunch=orig, keys=True)
                out_edges = self.trans_net.out_edges(nbunch=dest, keys=True)
                if arc not in in_edges and arc not in out_edges:
                    aggr_com_flows += self.com_flows[pair, arc]
            self.model.addConstr(aggr_com_flows == self.arc_flows[arc],
                                 name=f"flow_coupling_{arc}")

        # Add flow conservation constraints.
        for pair in self.od_pairs:
            orig = pair[0]
            dest = pair[1]
            demand = self.dem_net.edges[pair]['demand']

            # Flow conservation at the origin node.
            out_flow = gp.LinExpr()
            for arc in self.trans_net.out_edges(nbunch=orig, keys=True):
                out_flow += self.com_flows[pair, arc]
            self.model.addConstr(out_flow == demand,
                                 name=f"flow_cons_{orig}")
                
            # Flow conservation at the destination node.
            in_flow = gp.LinExpr()
            for arc in self.trans_net.in_edges(nbunch=dest, keys=True):
                in_flow += self.com_flows[pair, arc]
            self.model.addConstr(in_flow == demand,
                                 name=f"flow_cons_{dest}")
            
            # Flow conservation at the "inner" nodes.
            inner_nodes = [node for node in self.trans_net
                           if node not in [orig, dest]]
            for node in inner_nodes:
                in_flow = gp.LinExpr()
                for arc in self.trans_net.in_edges(nbunch=node, keys=True):
                    head = arc[0]
                    # No commodity flows for the outgoing arcs of the
                    # destination node.
                    if head != dest:
                        in_flow += self.com_flows[pair, arc]
                    
                out_flow = gp.LinExpr()
                for arc in self.trans_net.out_edges(nbunch=node, keys=True):
                    tail = arc[1]
                    # No commodity flows for the incoming arcs of the
                    # origin node.
                    if tail != orig:
                        out_flow += self.com_flows[pair, arc]
                        
                self.model.addConstr(in_flow == out_flow,
                                     name=f"flow_cons_{node}")

        # Add linearized Wardrop constraints.
        for pair in self.od_pairs:
            orig = pair[0]
            dest = pair[1]
            for arc in self.trans_net.edges:
                head = arc[0]
                tail = arc[1]
                wardrop_constr = gp.LinExpr()

                # No variables for minimum travel costs at the
                # destination nodes (they are all 0).
                if head != dest:
                    wardrop_constr -= self.min_costs[pair, head]
                if tail != dest:
                    wardrop_constr += self.min_costs[pair, tail]

                # Add tolls (if the arc is a toll arc).
                if self.is_toll_arc[arc]:
                    wardrop_constr += self.tolls[arc]
                
                # Add fixed travel costs.
                fix_cost = self.trans_net.edges[arc]['fixedCost']
                wardrop_constr += fix_cost

                # Add flow-dependent costs.
                var_cost = self.trans_net.edges[arc]['variableCost']
                # Ignore marginal flow-dependent costs.
                if var_cost < self.tol:
                    continue
                wardrop_constr += var_cost*self.arc_flows[arc]

                self.model.addConstr(wardrop_constr >= 0,
                                     name=f"cost_{pair}_{arc}")

                in_edges = self.trans_net.in_edges(nbunch=orig, keys=True)
                out_edges = self.trans_net.out_edges(nbunch=dest, keys=True)
                if arc not in in_edges and arc not in out_edges:
                    # No commodity flow on an incoming (outgoing) arc of the
                    # origin (destination) node, i.e., complementarity is
                    # trivially satisfied.
                    self.model.addConstr(
                        wardrop_constr
                        <= (self.big_M[pair, arc]
                            *(1 - self.binary_vars[pair, arc])),
                        name=f"wardrop_cost_{pair}_{arc}"
                    )
                    self.model.addConstr(
                        self.com_flows[pair, arc]
                        <= (self.com_flow_bound[pair]
                            *self.binary_vars[pair, arc]),
                        name=f"wardrop_flow_{pair}_{arc}"
                    )

        # Valid inequalities for complementarity of forward/backward flows.
        if self.use_vi1:
          for pair in self.od_pairs:
            orig = pair[0]
            dest = pair[1]
            in_edges = self.trans_net.in_edges(nbunch=orig, keys=True)
            out_edges = self.trans_net.out_edges(nbunch=dest, keys=True)
            for node in self.trans_net.nodes:
                if node != orig and node != dest:
                    # No commodity flow on an incoming (outgoing) arc of the
                    # origin (destination) node, i.e., no binary variables.
                    for arc in self.trans_net.out_edges(nbunch=node, keys=True):
                        if arc not in in_edges and arc not in out_edges:
                            head = arc[0]
                            tail = arc[1]
                            expr = gp.LinExpr()
                            if self.trans_net.has_edge(tail, head):
                                for key in self.trans_net[tail][head]:
                                    back_arc = (tail, head, key)
                                    if (back_arc not in in_edges
                                        and back_arc not in out_edges):
                                        expr += self.binary_vars[pair, back_arc]
                                    self.model.addConstr(
                                        self.binary_vars[pair, arc]
                                        + (1.0/(key + 1))*expr
                                        <= 1
                                    )

        # Valid inequalities for tolls on arcs without flow.
        if self.use_vi2:
          for arc in self.trans_net.edges:
            if self.is_toll_arc[arc]:
                lin_expr = gp.LinExpr()
                for pair in self.od_pairs:
                    orig = pair[0]
                    dest = pair[1]
                    in_edges = self.trans_net.in_edges(nbunch=orig, keys=True)
                    out_edges = self.trans_net.out_edges(nbunch=dest, keys=True)
                    if arc not in in_edges and arc not in out_edges:
                        lin_expr += self.binary_vars[pair, arc]
                self.model.addConstr(
                    self.tolls[arc]
                    >= self.toll_bound[arc]*(1 - lin_expr)
                )                
                
    def extract_results(self, results_file):
        """Extract and write the solution."""
        # Extract Gurobi data.
        self.trans_net.graph['Runtime'] = time() - self.start_time
        self.trans_net.graph['NodeCount'] = self.model.getAttr('NodeCount')

        if (self.model.status == GRB.OPTIMAL
            or self.model.status == GRB.TIME_LIMIT):
            try:
                self.trans_net.graph['Gap'] = self.model.MIPGap
                self.trans_net.graph['Objective'] = self.model.objVal
                if self.model.status == GRB.OPTIMAL:
                    self.trans_net.graph['Status'] = 'Optimal'
                else:
                    self.trans_net.graph['Status'] = 'TimeLimit'
                self.trans_net.graph['UseVI1'] = int(self.use_vi1)
                self.trans_net.graph['UseVI2'] = int(self.use_vi2)

                revenues = 0.0
                for arc in self.trans_net.edges:
                    head = arc[0]
                    tail = arc[1]
                    
                    # Get toll and flow of this arc.
                    flow = self.arc_flows[arc].X
                    self.trans_net.edges[arc]['flow'] = flow
                    if self.is_toll_arc[arc]:
                        toll = self.tolls[arc].X
                        self.trans_net.edges[arc]['toll'] = toll
                        revenues += toll*flow
                    else:
                        toll = 0.0
                        
                    com_flow_sol = {}
                    for pair in self.od_pairs:
                        orig = pair[0]
                        dest = pair[1]
                        if head != dest and tail != orig:
                            key = f"orig{orig}dest{dest}"
                            com_flow_sol[key] = self.com_flows[pair, arc].X
                    self.trans_net.edges[arc]['comflow'] = com_flow_sol
                    
                    if self.is_toll_arc[arc]:
                        z_vars_sol = {}
                        for pair in self.od_pairs:
                            orig = pair[0]
                            dest = pair[1]
                            key = f"orig{orig}dest{dest}"
                            if (pair, arc) in self.binary_vars:
                                z_vars_sol[key] = round(
                                    self.binary_vars[pair, arc].X)
                        self.trans_net.edges[arc]['zVar'] = z_vars_sol

                    # Compute travel costs of this arc.
                    fix_cost = self.trans_net.edges[arc]['fixedCost']
                    var_cost = self.trans_net.edges[arc]['variableCost']
                    arc_cost = (var_cost*self.arc_flows[arc].X
                                 + fix_cost + toll)
                    self.trans_net.edges[arc]['cost'] = arc_cost
                self.trans_net.graph['Revenues'] = revenues
                    
                # Extract minimum travel cost data.
                for node in self.trans_net:
                    cost_sol = {}
                    for pair in self.od_pairs:
                        orig = pair[0]
                        dest = pair[1]
                        if node != dest:
                            key = f"orig{orig}dest{dest}"
                            cost_sol[key]\
                                = self.min_costs[pair, node].X
                    self.trans_net.nodes[node]['minTravelCost'] = cost_sol
            except:
                print('No incumbent solution found!')
                self.trans_net.graph['Status'] = 'NoIncumbent'
        else:
            print(f"Status: {self.model.STATUS}")
           
        # Write solution.
        nx.write_gml(self.trans_net, results_file)
            
        
if __name__ == '__main__':
    argparser = argparse.ArgumentParser()
    argparser.add_argument('--network_file', required=True,
                           help='Path to <network>_net.tntp or .gml file.')
    argparser.add_argument('--demand_file', required=True,
                           help='Path to <network>_trips.tntp or .gml file.')
    argparser.add_argument('--toll_file', default=None,
                           help='Path to .json file with toll data.')
    argparser.add_argument('--obj', default='rev', help='Objective function: "rev" or "max".')
    argparser.add_argument('--vi1', type=int, default=1,
                           help='Enable VI1 (complementarity): 1 = on, 0 = off.')
    argparser.add_argument('--vi2', type=int, default=1,
                           help='Enable VI2 (toll fixing): 1 = on, 0 = off.')
    arguments = argparser.parse_args()

    network_file = arguments.network_file
    demand_file = arguments.demand_file
    toll_file = arguments.toll_file
    obj = arguments.obj
    vi1 = bool(arguments.vi1)
    vi2 = bool(arguments.vi2)

    # Build the model.
    model = TollSettingModel(
        network_file,
        demand_file,
        toll_file,
        obj,
        vi1=vi1,
        vi2=vi2
    )

    # Solve the model.
    model.solve()
    
    # Determine VI suffix for the output filename.
    if vi1 and vi2:
        vi_suffix = ''
    elif vi1 and not vi2:
        vi_suffix = '_vi10'
    elif not vi1 and vi2:
        vi_suffix = '_vi01'
    else:
        vi_suffix = '_vi00'

    # Determine filename.
    if obj == 'rev':
        results_file = network_file.split('net')[0] + f'sol_rev{vi_suffix}.gml'
    else:
        results_file = network_file.split('net')[0] + f'sol_max{vi_suffix}.gml'

    # Write results.
    model.extract_results(results_file)
