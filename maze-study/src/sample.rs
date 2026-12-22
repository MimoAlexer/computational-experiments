//! The production samplers. They share a grid representation, never tree weights.
use crate::grid::{Grid, Tree};
use crate::rng::Rng;
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Method {
    Dfs,
    DfsNw,
    Kruskal,
    Wilson,
    WilsonNw,
}
use Method::*;
pub const METHODS: [Method; 5] = [Dfs, DfsNw, Kruskal, Wilson, WilsonNw];

impl Method {
    pub fn name(self) -> &'static str {
        match self {
            Dfs => "dfs_random",
            DfsNw => "dfs_nw",
            Kruskal => "kruskal",
            Wilson => "wilson_random",
            WilsonNw => "wilson_nw",
        }
    }
    pub fn tag(self) -> usize {
        match self {
            Dfs | DfsNw => 3,
            Kruskal => 4,
            Wilson | WilsonNw => 5,
        }
    }
    pub fn root(self, random: usize) -> Option<usize> {
        match self {
            Dfs | Wilson => Some(random),
            DfsNw | WilsonNw => Some(0),
            Kruskal => None,
        }
    }
    pub fn generate(self, g: &Grid, random: usize, key: u64) -> Tree {
        let r = &mut Rng::new(key);
        match self {
            Dfs | DfsNw => dfs(g, self.root(random).unwrap(), r),
            Kruskal => kruskal(g, r),
            Wilson | WilsonNw => wilson(g, self.root(random).unwrap(), r),
        }
    }
}
fn dfs(g: &Grid, root: usize, r: &mut Rng) -> Tree {
    let mut t = Tree::new(g.n);
    let mut stack = vec![root];
    let mut visited = vec![false; g.n];
    visited[root] = true;
    while let Some(&a) = stack.last() {
        let mut choices = [0; 4];
        let mut count = 0;
        for &b in &g.neighbors[a] {
            if !visited[b] {
                choices[count] = b;
                count += 1;
            }
        }
        if count == 0 {
            stack.pop();
        } else {
            let b = choices[r.below(count)];
            t.add(a, b);
            visited[b] = true;
            stack.push(b);
        }
    }
    t
}
fn find(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}
fn kruskal(g: &Grid, r: &mut Rng) -> Tree {
    let mut t = Tree::new(g.n);
    let mut parent = (0..g.n).collect::<Vec<_>>();
    let mut size = vec![1; g.n];
    let mut edges = g.edges.clone();
    // Fisher-Yates revealed from the tail. Unseen edges need no draws after completion.
    for k in (0..edges.len()).rev() {
        edges.swap(k, r.below(k + 1));
        let (a, b) = edges[k];
        let (mut i, mut j) = (find(&mut parent, a), find(&mut parent, b));
        if i != j {
            t.add(a, b);
            if size[i] < size[j] {
                std::mem::swap(&mut i, &mut j);
            }
            parent[j] = i;
            size[i] += size[j];
            if size[i] == g.n {
                break;
            }
        }
    }
    t
}
fn wilson(g: &Grid, root: usize, r: &mut Rng) -> Tree {
    let mut t = Tree::new(g.n);
    let mut inside = vec![false; g.n];
    inside[root] = true;
    let mut next = vec![g.n; g.n];
    for launch in 0..g.n {
        let mut a = launch;
        // The final exit from each vertex overwrites a loop on every revisit.
        while !inside[a] {
            let nbr = &g.neighbors[a];
            next[a] = nbr[r.below(nbr.len())];
            a = next[a];
        }
        a = launch;
        while !inside[a] {
            let b = next[a];
            t.add(a, b);
            inside[a] = true;
            a = b;
        }
    }
    t
}
