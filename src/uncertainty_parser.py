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

class UncertaintyParser:
    """
    Parser for the uncertainty parameterizations of a
    Gamma-robust transportation network.
    """
    def __init__(self, transport_network, od_pairs, uncertainty_file=None):
        self.trans_net = transport_network
        self.od_pairs = od_pairs
        self.arc_cnt = self.trans_net.number_of_edges()
        
        # Check for uncertainties.
        if (uncertainty_file is not None
            and not os.path.exists(uncertainty_file)):
            raise FileNotFoundError('No parameterization found!')
        self.uncertainty_file = uncertainty_file

    def parse(self, tol=1e-08):
        # Parse the uncertainty parameterization.
        if self.uncertainty_file is None:
            # If no uncertainty parameterization is specified,
            # we treat the network as certain.
            print('Considering a deterministic network...')
            gamma = {pair: 0 for pair in self.od_pairs}
            deviations = {arc: 0 for arc in self.trans_net.edges}
            uncertainty_data = {
                'Gamma': gamma,
                'maxDeviations': deviations
            }
        else:
            with open(self.uncertainty_file, 'r') as file:
                data_from_file = file.read()
            file.close()
            uncertainty_data = json.loads(data_from_file)

            # Check given uncertainty parameterization for validity.
            if 'Gamma' not in uncertainty_data:
                raise ValueError('No Gamma specified!')

            gamma = uncertainty_data['Gamma']
            if not isinstance(gamma, dict):
                raise TypeError('Gamma values must be given as dictionary!')
            
            for pair in self.od_pairs:
                if (not isinstance(gamma[str(pair)], int)
                    and not isinstance(gamma[str(pair)], float)):
                    raise TypeError('Gamma must be a scalar!')

                # If Gamma is fractional, consider the closest integer.
                if abs(gamma[str(pair)] - int(gamma[str(pair)])) > tol:
                    print(f"Rounded Gamma value for OD pair {pair}.")
                    gamma[str(pair)] = int(round(gamma[str(pair)]))
                    
                    if gamma[str(pair)] < 0 or gamma[str(pair)] > self.arc_cnt:
                        raise ValueError('Gamma must be between 0 and |A|!')

            if 'maxDeviations' not in uncertainty_data:
                raise ValueError('No deviations specified!')

            deviations = uncertainty_data['maxDeviations']
            if not isinstance(deviations, dict):
                raise TypeError('Deviations must be given as dictionary!')
            
            is_nonneg = all(dev >= 0 for dev in deviations.values())
            if not is_nonneg:
                raise ValueError('Deviations must be non-negative!')

            # Convert keys of the dictionary into arc tuples.
            deviations\
                = {eval(key): value for key, value in deviations.items()}
            gamma = {eval(key): value for key, value in gamma.items()}
            uncertainty_data['Gamma'] = gamma
            uncertainty_data['maxDeviations'] = deviations
        return uncertainty_data
