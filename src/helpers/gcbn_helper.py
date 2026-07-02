import numpy as np

def ecdf(data):
    """ Compute ECDF """
    x = np.sort(data)
    n = x.size
    y = np.arange(1, n + 1) / (n + 1)
    return (x, y)


def construct_bn_structure(data, nflors, include_u_roof=True, test_bn_nflors=False):

    if test_bn_nflors:
        # --- test only 4 floors ---
        nflors = 3
        data = data.iloc[:, 0:nflors * 4]
        include_u_roof = False
        # ----

    variable_name = data.columns.tolist()
    # NODE POSITIONS OF THE BN
    # --------
    x_coords = list(range(1, 5))
    y_coords = list(range(1, nflors + 1))

    # Assign positions left-to-right, then top-to-bottom across the grid.
    if include_u_roof:
        variable_names = variable_name[:-1]  # Exclude the roof node for position assignment
    else:
        variable_names = variable_name

    if len(variable_names) > len(x_coords) * len(y_coords):
        raise ValueError("Not enough grid positions for all variables.")

    custom_node_positions = {
        var: (x_coords[i % len(x_coords)], y_coords[i // len(x_coords)])
        for i, var in enumerate(variable_names)
    }

    if include_u_roof:
        # add to the last y and last x +1 coordinates for the roof node ( upper right corner)
        custom_node_positions[variable_name[-1]] = (x_coords[-1] + 1, y_coords[-1])

    # Parent structure of the BN:
    # - Nodes at indices 0, 4, 8, ... have no parents.
    # - Other nodes use the node 4 positions ahead as parent (if it exists).

    parents = [None] * len(variable_names)
    for i in range(len(variable_names)):
        if i % 4 == 0 and i != len(variable_names) - 4:
            parents[i] = [i + 4]
        elif i + 4 < len(variable_names):
            parents[i] = [i - 1, i + 4]
        elif i >= (nflors * 3) - 1 and i != len(variable_names) - 4:
            parents[i] = [i - 1]
        else:
            parents[i] = []
    for i in range(len(variable_names)):
        if (i + 1) % 4 == 0 and i != len(variable_names) - 1:
            parents[i].append(i + 3)

    if include_u_roof:
        parents.append([len(variable_names) - 1])
    # # ------------
    # is_dag = is_parent_structure_dag(parents, len(variable_name))
    # print(f"Parent structure is DAG: {is_dag}")
    # if is_dag == False:
    #     raise ValueError("The parent structure should create a DAG")

    return custom_node_positions, parents, variable_name, data
