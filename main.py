import math
import os


def prune_dominated(masks):
    """Drop every subset that another subset contains."""
    masks.sort(key=lambda mask: -mask.bit_count())
    kept = []
    for mask in masks:
        for other in kept:
            if mask & ~other == 0:
                break
        else:
            kept.append(mask)
    return kept


def solve_instance(universe_size, subsets):
    full = (1 << universe_size) - 1
    masks = [mask for mask in set(subsets) if mask]
    covered = 0
    for mask in masks:
        covered |= mask
    if covered != full:
        return -1

    masks = prune_dominated(masks)

    # Elements that only one subset can cover force that subset in.
    taken = 0
    uncovered = full
    while True:
        degree = [0] * universe_size
        sole = [0] * universe_size
        for mask in masks:
            rest = mask & uncovered
            while rest:
                bit = rest & -rest
                element = bit.bit_length() - 1
                degree[element] += 1
                sole[element] = mask
                rest ^= bit
        forced = {sole[e] for e in range(universe_size) if degree[e] == 1}
        if not forced:
            break
        for mask in forced:
            if mask & uncovered:
                taken += 1
                uncovered &= ~mask
        if not uncovered:
            return taken
        masks = [mask for mask in masks if mask & uncovered]
    if not uncovered:
        return taken

    masks = prune_dominated(list({mask & uncovered for mask in masks}))

    # Renumber the remaining elements so the hardest ones (fewest
    # covering subsets, then smallest conflict set) get the low bits.
    degree = [0] * universe_size
    conflict = [0] * universe_size
    for mask in masks:
        rest = mask
        while rest:
            bit = rest & -rest
            element = bit.bit_length() - 1
            degree[element] += 1
            conflict[element] |= mask
            rest ^= bit
    elements = sorted(
        (e for e in range(universe_size) if uncovered >> e & 1),
        key=lambda e: (degree[e], (conflict[e] & uncovered).bit_count()),
    )
    new_bit = {element: 1 << index for index, element in enumerate(elements)}
    renumbered = []
    for mask in masks:
        new_mask = 0
        rest = mask
        while rest:
            bit = rest & -rest
            new_mask |= new_bit[bit.bit_length() - 1]
            rest ^= bit
        renumbered.append(new_mask)
    masks = renumbered
    size = len(elements)
    uncovered = (1 << size) - 1
    largest = max(mask.bit_count() for mask in masks)

    by_element = [[] for _ in range(size)]
    conflict = [0] * size
    for mask in masks:
        rest = mask
        while rest:
            bit = rest & -rest
            element = bit.bit_length() - 1
            by_element[element].append(mask)
            conflict[element] |= mask
            rest ^= bit
    by_element = [tuple(group) for group in by_element]

    # Primal-dual weights: raise the weight of every uncovered element
    # evenly until some subset is tight, take that subset, repeat. The
    # weights stay dual feasible, so their sum bounds any cover below,
    # and the subsets taken along the way are a cover themselves.
    weight = [0.0] * size
    subset_weight = [0.0] * len(masks)
    rest = uncovered
    dual_cover = 0
    while rest:
        best_index = -1
        best_step = 1e18
        for index, mask in enumerate(masks):
            inside = (mask & rest).bit_count()
            if inside:
                step = (1.0 - subset_weight[index]) / inside
                if step < best_step:
                    best_step = step
                    best_index = index
        bits = rest
        while bits:
            bit = bits & -bits
            weight[bit.bit_length() - 1] += best_step
            bits ^= bit
        for index, mask in enumerate(masks):
            subset_weight[index] += best_step * (mask & rest).bit_count()
        dual_cover += 1
        rest &= ~masks[best_index]

    # Greedy cover as a second upper bound.
    rest = uncovered
    greedy_cover = 0
    while rest:
        chosen = max(masks, key=lambda mask: (mask & rest).bit_count())
        greedy_cover += 1
        rest &= ~chosen
    upper = min(dual_cover, greedy_cover)

    # Weight sums of any mask, by byte-sized chunks of its bits.
    tables = []
    for start in range(0, size, 8):
        table = [0.0]
        for element in range(start, min(start + 8, size)):
            value = weight[element]
            table += [entry + value for entry in table]
        tables.append(table)

    def packing_bound(mask, limit):
        # Elements no two of which share a subset each need their own.
        count = 0
        available = mask
        while available:
            element = (available & -available).bit_length() - 1
            count += 1
            if count > limit:
                return count
            available &= ~conflict[element]
        return count

    lower = max(
        -(-size // largest),
        packing_bound(uncovered, size),
        math.ceil(sum(weight) - 1e-9),
    )
    if lower >= upper:
        return taken + upper

    failed = {}

    def search(mask, budget, remaining):
        if not mask:
            return True
        if budget == 0 or remaining > budget * largest:
            return False
        seen = failed.get(mask)
        if seen is not None and seen >= budget:
            return False
        # Both bounds inlined: this runs at every search node.
        total = 0.0
        shift = 0
        for table in tables:
            total += table[(mask >> shift) & 255]
            shift += 8
        if total > budget + 1e-9:
            failed[mask] = budget
            return False
        count = 0
        available = mask
        while available:
            element = (available & -available).bit_length() - 1
            count += 1
            if count > budget:
                failed[mask] = budget
                return False
            available &= ~conflict[element]
        element = (mask & -mask).bit_length() - 1
        for candidate in by_element[element]:
            newly = candidate & mask
            if search(mask & ~newly, budget - 1, remaining - newly.bit_count()):
                return True
        if failed.get(mask, -1) < budget:
            failed[mask] = budget
        return False

    for budget in range(lower, upper):
        if search(uncovered, budget, size):
            return taken + budget
    return taken + upper


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(input_dir)[0]
    with open(os.path.join(input_dir, name), "rb") as handle:
        numbers = list(map(int, handle.read().split()))
    position = 1
    answers = []
    for _ in range(numbers[0]):
        universe_size = numbers[position]
        subset_count = numbers[position + 1]
        position += 2
        subsets = []
        for _ in range(subset_count):
            count = numbers[position]
            position += 1
            mask = 0
            for _ in range(count):
                mask |= 1 << numbers[position]
                position += 1
            subsets.append(mask)
        answers.append(str(solve_instance(universe_size, subsets)))
    os.makedirs(output_dir, exist_ok=True)
    with open(os.path.join(output_dir, name[:-3] + ".out"), "w") as handle:
        handle.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
