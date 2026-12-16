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

class NetworkChecker:
    """
    Class for checking whether the required network properties
    are satisfied.
    """
    def __init__(self, transport_network, od_pairs):
        self.trans_net = transport_network
        self.od_pairs = od_pairs

    def check_properties(self):
        """Check the properties of the transport network."""
        self.check_connectivity()
        self.check_paths_to_destinations()
        has_parallel_arcs = self.check_parallel_arcs()
        return has_parallel_arcs

    def check_connectivity(self):
        """Check for strong/weak connectivity."""
        is_strongly_connected = nx.is_strongly_connected(self.trans_net)
        if is_strongly_connected:
            print('Network is strongly connected.')
        else:
            print('Network is not strongly connected.')
            is_weakly_connected = nx.is_weakly_connected(self.trans_net)
            if is_weakly_connected:
                print('Network is weakly connected.')
            else:
                print('Network is not weakly connected.')

    def check_paths_to_destinations(self):
        """Check whether there is at least one path from each node
        (except for the destination nodes) to each destination."""
        for pair in self.od_pairs:
            dest = pair[1]
            for node in self.trans_net.nodes:
                if node != dest:
                    has_path = nx.has_path(self.trans_net, node, dest)
                    assert has_path, f"No path from {node} to {dest}!"

    def check_parallel_arcs(self):
        """Check for parallel arcs in the network."""
        for (head, tail, key) in self.trans_net.edges:
            if len(self.trans_net[head][tail]) > 1:
                print('Network has parallel arcs.')
                return True
        print('Network does not have parallel arcs.')
        return False
