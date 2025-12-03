// Precomputed Leonardo numbers. 
// L(0)=1, L(1)=1, L(n) = L(n-1) + L(n-2) + 1
// These cover sizes up to reasonable memory limits for 64-bit systems.
const LEONARDO_NUMS: &[usize] = &[
    1, 1, 3, 5, 9, 15, 25, 41, 67, 109, 177, 287, 465, 753, 1219, 1973, 3193, 
    5167, 8361, 13529, 21891, 35421, 57313, 92735, 150049, 242785, 392835, 
    635621, 1028457, 1664079, 2692537, 4356617, 7049155, 11405773, 18454929, 
    29860703, 48315633, 78176337, 126491971, 204668309, 331160281, 535828591,
    866988873, 1402817465, 2269806339, 3672623805,
];

/// Main entry point for Smoothsort
pub fn smooth_sort<T: Ord>(arr: &mut [T]) {
    let len = arr.len();
    if len < 2 {
        return;
    }

    // `p` is a bitmap representing the forest of trees.
    // `b` tracks the current bit/tree we are interacting with.
    // `c` tracks the current index in the Leonardo sequence.
    let mut p: usize = 1;
    let mut b: usize = 1;
    let mut c: usize = 1;
    
    // 1. Build the Heap of Heaps (The Forest)
    // We iterate through the array, building up the forest structure.
    for i in 0..len - 1 {
        // If the last two trees are L(c-2) and L(c-1), we merge them 
        // with the new node to form L(c).
        // This corresponds to p ending in binary ...11
        if p & 7 == 3 {
            b = b.wrapping_add(1);
            c = c.wrapping_add(1);
            p = (p >> 2) | 1;
        } else if p & 3 == 1 {
            // If the last tree was L(1), and we can't merge,
            // we shift context.
            if len - 1 - i < LEONARDO_NUMS[b] { 
                 // Stop growing structure if nearing end
                c -= 1; 
            } else {
                b = b.wrapping_add(1);
                c = c.wrapping_add(1);
                p = (p << 1) | 1;
                while c > 1 {
                    b -= 1;
                    c -= 1;
                }
            }
        } else {
            // Start a new tree
            if len - 1 - i < LEONARDO_NUMS[b] {
                c -= 1;
            } else {
                b = b.wrapping_add(1);
                c = c.wrapping_add(1);
                p = (p << 1) | 1;
                while c > 0 {
                    b -= 1;
                    c -= 1;
                }
            }
        }
        
        // Restore order between the roots of the forest
        trinkle(arr, i, p, b, c);
    }

    // 2. Deconstruct the Heap
    // We shrink the heap from the end, exposing children as new roots
    // and maintaining the forest order.
    for i in (0..len).rev() {
        if b < 1 {
            // Should not happen in valid flow, but safety break
            break;
        }
        
        // If the current tree is size 1 (L(1) or L(0)), simply remove it 
        // from calculations (p >>= 1) as it is now in its final sorted position.
        if c <= 1 {
            // Avoid underflow when c==0
            b = b.saturating_sub(1);
            if c > 0 {
                c -= 1;
            }
            p >>= 1;
            while c > 0 && p & 1 == 0 {
                b = b.saturating_sub(1);
                c -= 1;
                p >>= 1;
            }
        } else {
            // If the tree is large, removing the root exposes two children.
            // These children become new roots in the forest.
            p = (p << 2) | 3; // Break one tree into two (binary ...1 -> ...11)
            b = b.saturating_sub(2);
            c = c.saturating_sub(2);
            
            // Fix the left child
            // Calculate index of left child root: i - 1 - size_of_right_child
            let right_child_size = LEONARDO_NUMS[c]; // L(c-1)
            if i < 1 + right_child_size {
                continue;
            }
            let left_root_idx = i - 1 - right_child_size;
            
            // Since we exposed a child, it might be out of order with the rest
            // of the forest roots to its left.
            semi_trinkle(arr, left_root_idx, p >> 1, b + 1, c + 1);
            
            // Fix the right child
            trinkle(arr, i - 1, p, b, c);
        }
    }
}

/// Trinkle (Triangular Sift): 
/// Combines the logic of sifting down within a tree and ordering the roots of the forest.
/// It ensures that the current root `root_idx` is smaller than the roots of the trees to its left.
fn trinkle<T: Ord>(arr: &mut [T], mut root_idx: usize, mut p: usize, mut b: usize, mut c: usize) {
    while p != 1 {
        // Find the root of the tree immediately to the left
        let dist = LEONARDO_NUMS[b]; // Size of current tree
        let prev_root_idx = match root_idx.checked_sub(dist) {
            Some(idx) => idx,
            None => break, // No valid left root — stop trinkling
        };
        
        if arr[prev_root_idx] <= arr[root_idx] {
            break; // Order is correct
        }
        
        // If the current node (root_idx) has children, and those children are 
        // already larger than the previous root, we don't swap roots. 
        // We just sift inside the current tree.
        if c > 1 {
            let right_child = match root_idx.checked_sub(1) {
                Some(idx) => idx,
                None => break,
            };
            let left_child = match right_child.checked_sub(LEONARDO_NUMS[c - 2]) {
                Some(idx) => idx,
                None => break,
            };
            if arr[prev_root_idx] <= arr[right_child] && arr[prev_root_idx] <= arr[left_child] {
                break;
            }
        }
        
        // Swap with the root to the left
        arr.swap(root_idx, prev_root_idx);
        
        // Update pointers to look at the previous tree
        root_idx = prev_root_idx;
        
        // Move p and size trackers to the previous tree
        p >>= 1; 
        while p & 1 == 0 {
            p >>= 1;
            b = b.saturating_sub(1);
            c = c.saturating_sub(1);
        }
        b = b.saturating_sub(1);
        c = c.saturating_sub(1);
    }
    
    // Once the element settles among the roots, it might violate the heap property
    // inside its specific Leonardo tree. Fix that.
    sift_down(arr, root_idx, c);
}

/// Semi-Trinkle:
/// Similar to Trinkle, but typically used when we know the element is already 
/// the root of a valid heap, but we just exposed it (during deconstruction) 
/// and need to check it against the forest to the left.
fn semi_trinkle<T: Ord>(arr: &mut [T], root_idx: usize, p: usize, b: usize, c: usize) {
    let dist = LEONARDO_NUMS[b];
    let prev_root_idx = match root_idx.checked_sub(dist) {
        Some(idx) => idx,
        None => return, // No tree to left: nothing to compare
    };
    
    // If there is a tree to the left and its root is larger
    if p & 1 != 0 && arr[root_idx] < arr[prev_root_idx] {
        arr.swap(root_idx, prev_root_idx);
        trinkle(arr, prev_root_idx, p, b, c);
    }
}

/// Standard Sift-Down for a Leonardo Heap
/// Ensures the node at `root_idx` is larger than its children (Max-Heap property).
fn sift_down<T: Ord>(arr: &mut [T], mut root_idx: usize, mut c: usize) {
    // While the current tree has children (c >= 2 means L(c) >= 3, so it has kids)
    while c >= 2 {
        let right_child = match root_idx.checked_sub(1) {
            Some(idx) => idx,
            None => break,
        };
        let left_child = match right_child.checked_sub(LEONARDO_NUMS[c - 2]) {
            Some(idx) => idx,
            None => break,
        };
        
        let mut swap_target = right_child;
        let mut next_c = c - 2; // Follow right child path (L(c-2))
        
        // Determine which child is larger
        if arr[right_child] < arr[left_child] {
            swap_target = left_child;
            next_c = c - 1; // Follow left child path (L(c-1))
        }
        
        // If root is larger than largest child, we are done
        if arr[swap_target] <= arr[root_idx] {
            break;
        }
        
        // Otherwise swap and continue down
        arr.swap(root_idx, swap_target);
        root_idx = swap_target;
        c = next_c;
    }
}

fn main() {
    // Test Case 1: Random data
    let mut data = vec![5, 1, 9, 3, 7, 2, 8, 4, 6, 0];
    println!("Original: {:?}", data);
    smooth_sort(&mut data);
    println!("Sorted:   {:?}", data);

    // Test Case 2: Nearly sorted (Smoothsort best case)
    let mut nearly_sorted = vec![1, 2, 3, 4, 5, 6, 8, 7, 9, 10];
    smooth_sort(&mut nearly_sorted);
    println!("Result 2: {:?}", nearly_sorted);
}