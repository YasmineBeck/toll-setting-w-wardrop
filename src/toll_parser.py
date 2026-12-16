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
import json
import os

class TollParser:
    """
    Parser for the toll data of a transportation network.
    """
    def __init__(self, transport_network, toll_file=None):
        self.trans_net = transport_network
        
        # Check for toll data.
        if toll_file is not None and not os.path.exists(toll_file):
            raise FileNotFoundError('Cannot find toll data file!')
        self.toll_file = toll_file

    def parse(self):
        # Parse the data on the tolls.
        if self.toll_file is None:
            # If no toll data is specified, we treat the network
            # as toll free.
            print('Treating the network as toll free...')
            toll_bounds = {}
        else:
            with open(self.toll_file, 'r') as file:
                data_from_file = file.read()
            file.close()
            toll_data = json.loads(data_from_file)

            toll_bounds = {}
            for arc in self.trans_net.edges:
                if str(arc) in toll_data:
                    bound = toll_data[str(arc)]
                    toll_bounds[arc] = bound
                    if bound < 0:
                        raise ValueError('Toll bounds must be >= 0!')
        return toll_bounds
