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
import networkx as nx
import os
import pandas as pd

class NetworkParser:
    """
    Parser for traffic network tntp-files.
    """
    def __init__(self, network_file, demand_file=None):
        assert network_file is not None, 'A network must be specified!'
        if not os.path.exists(network_file):
            raise FileNotFoundError('Cannot find network file!')
        self.network_file = network_file
        base_name = os.path.splitext(os.path.basename(network_file))[0]
        network_name = base_name.split('_')[0]

        # Extract the path to the demand file unless explicitly given.
        if demand_file is None:
            file_path = os.path.dirname(network_file)
            demand_file = f"{file_path}/{network_name}_trips.tntp"
        if not os.path.exists(demand_file):
            raise FileNotFoundError('Cannot find demand file!')
        self.demand_file = demand_file
        
        # Build demand and transport networks.
        self.transport_network = nx.MultiDiGraph(name=network_name,
                                                 path=network_file)
        self.demand_network = nx.DiGraph(name=network_name,
                                         path=demand_file)

    def parse(self):
        """Parse the network data."""
        self.parse_demand()
        self.parse_nodes()
        self.parse_arcs()
        gml_file = self.network_file.replace('.tntp', '.gml')
        nx.write_gml(self.transport_network, gml_file)
        return self.transport_network, self.demand_network

    def parse_demand(self):
        """Parse the travel demand data."""
        # This part of the code is based on the script provided in the
        # GitHub repository bstabler/TransportationNetworks/_scripts/.
        demand_file = open(self.demand_file, 'r')
        all_rows = demand_file.read()
        blocks = all_rows.split('Origin')[1:]
        for idx in range(len(blocks)):
            # Determine all OD pairs and add the associated travel demand.
            orig = blocks[idx].split('\n')
            orig_dests = orig[1:]
            dests = [eval('{' + dest.replace(';',',').replace(' ','') + '}')
                     for dest in orig_dests]
            orig = int(orig[0])
            self.demand_network.add_node(orig)
            for idx in range(len(dests)):
                for dest, data in dests[idx].items():
                    if data > 0:
                        self.demand_network.add_node(dest)
                        self.demand_network.add_edge(orig, dest, demand=data)

        self.od_pair_cnt = self.demand_network.number_of_edges()
        gml_file = self.demand_file.replace('.tntp', '.gml')
        nx.write_gml(self.demand_network, gml_file)
                    
    def parse_nodes(self):
        """"Parse the nodes of the traffic network."""
        node_line = pd.read_csv(self.network_file, skiprows=1, nrows=1,
                                header=None, sep=' ')
        node_cnt = int(node_line.iloc[0][3])
        nodes = [node for node in range(1, node_cnt + 1)]
        self.transport_network.add_nodes_from(nodes)

    def parse_arcs(self):
        """"Parse the arcs of the traffic network."""
        # This part of the code is based on the script provided in the
        # GitHub repository bstabler/TransportationNetworks/_scripts/.
        arc_data = pd.read_csv(self.network_file, skiprows=8, sep='\t')
        trimmed= [col.strip().lower() for col in arc_data.columns]
        arc_data.columns = trimmed
        
        # Drop the first and last columns.
        arc_data.drop(['~', ';'], axis=1, inplace=True)
        arc_cnt = len(arc_data)

        # Parse the arcs of the traffic network and their associated data.
        for idx in range(arc_cnt):
            head = arc_data['init_node'][idx]
            tail = arc_data['term_node'][idx]

            # Get the costs of this arc.
            fix_cost = float(arc_data['free_flow_time'][idx])
            cap = float(arc_data['capacity'][idx])
            power = arc_data['power'][idx]
            coeff = float(arc_data['b'][idx])
            var_cost = (10*coeff*float(fix_cost))/cap
            
            # Add the arc and its data to the network.
            self.transport_network.add_edge(
                head,
                tail,
                fixedCost=fix_cost,
                variableCost=var_cost,
                capacity=cap
            )

if __name__ == '__main__':
    argparser = argparse.ArgumentParser()
    argparser.add_argument('--network_file', required=True,
                           help='Path to <network>_net.tntp or .gml file.')
    argparser.add_argument('--demand_file', default=None,
                           help='Path to <network>_trips.tntp or .gml file.')
    arguments = argparser.parse_args()
    
    network_file = arguments.network_file
    demand_file = arguments.demand_file

    if demand_file is None:
        demand_file = network_file.replace('net', 'trips')
        
    parser = NetworkParser(network_file, demand_file)
    transport_net, demand_net = parser.parse()

