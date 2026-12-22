//! Open rectangular grid and a compact adjacency list for its spanning trees.
pub struct Grid {
    pub w: usize,
    pub h: usize,
    pub n: usize,
    pub edges: Vec<(usize, usize)>,
    pub neighbors: Vec<Vec<usize>>,
}

impl Grid {
    pub fn new(w: usize, h: usize) -> Self {
        assert!(w > 0 && h > 0);
        let n = w * h;
        let mut edges = Vec::new();
        let mut neighbors = vec![Vec::new(); n];
        for i in 0..n {
            let mut connect = |j: usize| {
                edges.push((i, j));
                neighbors[i].push(j);
                neighbors[j].push(i);
            };
            if i % w + 1 < w {
                connect(i + 1)
            }
            if i + w < n {
                connect(i + w)
            }
        }
        Self {
            w,
            h,
            n,
            edges,
            neighbors,
        }
    }
    pub fn distance(&self, a: usize, b: usize) -> usize {
        (a % self.w).abs_diff(b % self.w) + (a / self.w).abs_diff(b / self.w)
    }
    pub fn boundary(&self, i: usize) -> bool {
        let (x, y) = (i % self.w, i / self.w);
        x == 0 || x + 1 == self.w || y == 0 || y + 1 == self.h
    }
    pub fn bit(&self, i: usize, j: usize) -> usize {
        let e = (i.min(j), i.max(j));
        1 << self.edges.iter().position(|&x| x == e).unwrap()
    }
}

#[derive(Clone)]
pub struct Tree {
    links: Vec<[usize; 4]>,
    degree: Vec<u8>,
}

impl Tree {
    pub fn new(n: usize) -> Self {
        Self {
            links: vec![[0; 4]; n],
            degree: vec![0; n],
        }
    }
    pub fn add(&mut self, i: usize, j: usize) {
        for (a, b) in [(i, j), (j, i)] {
            self.links[a][self.degree[a] as usize] = b;
            self.degree[a] += 1;
        }
    }
    pub fn around(&self, i: usize) -> &[usize] {
        &self.links[i][..self.degree[i] as usize]
    }
    pub fn edges(&self) -> usize {
        self.degree.iter().map(|&x| x as usize).sum::<usize>() / 2
    }
    pub fn tiny_mask(&self, g: &Grid) -> usize {
        assert!(g.edges.len() < usize::BITS as usize);
        g.edges.iter().enumerate().fold(0, |m, (k, &(i, j))| {
            m | ((self.around(i).contains(&j) as usize) << k)
        })
    }
    /// Conventional hexadecimal integer, least significant bit = first edge.
    pub fn hex(&self, g: &Grid) -> String {
        let mut text = String::new();
        for chunk in g.edges.chunks(4).rev() {
            let mut digit = 0;
            for (bit, &(i, j)) in chunk.iter().enumerate() {
                if self.around(i).contains(&j) {
                    digit |= 1 << bit;
                }
            }
            text.push(char::from_digit(digit, 16).unwrap());
        }
        text
    }
    pub fn from_mask(g: &Grid, mask: usize) -> Self {
        let mut t = Self::new(g.n);
        for (bit, &(i, j)) in g.edges.iter().enumerate() {
            if mask & (1 << bit) != 0 {
                t.add(i, j)
            }
        }
        t
    }
    pub fn bfs(&self, start: usize) -> Traversal {
        let n = self.links.len();
        let mut order = Vec::with_capacity(n);
        let mut parent = vec![n; n];
        let mut depth = vec![0usize; n];
        parent[start] = start;
        order.push(start);
        let mut head = 0;
        while head < order.len() {
            let u = order[head];
            head += 1;
            for &v in self.around(u) {
                if parent[v] == n {
                    parent[v] = u;
                    depth[v] = depth[u] + 1;
                    order.push(v);
                }
            }
        }
        Traversal {
            parent,
            depth,
            order,
        }
    }
    pub fn checked(&self, g: &Grid) -> Traversal {
        assert_eq!(self.links.len(), g.n);
        assert_eq!(self.edges(), g.n - 1);
        for i in 0..g.n {
            for &j in self.around(i) {
                assert_eq!(g.distance(i, j), 1);
            }
        }
        let walk = self.bfs(0);
        assert_eq!(walk.order.len(), g.n);
        walk
    }
}

pub struct Traversal {
    pub parent: Vec<usize>,
    pub depth: Vec<usize>,
    pub order: Vec<usize>,
}

impl Traversal {
    pub fn diameter(&self, t: &Tree) -> usize {
        let extreme = *self.order.last().unwrap();
        let second = t.bfs(extreme);
        second.depth[*second.order.last().unwrap()]
    }
    /// Each cut contributes exactly once for every separated unordered pair.
    pub fn sum_distances(&self) -> u64 {
        let n = self.order.len() as u64;
        let mut sizes = vec![1_u64; n as usize];
        let mut sum = 0;
        for &i in self.order[1..].iter().rev() {
            let s = sizes[i];
            sum += s * (n - s);
            sizes[self.parent[i]] += s;
        }
        sum
    }
    /// Ascend the two branches until they meet. Compare axes at the LCA too.
    pub fn route(&self, g: &Grid, mut a: usize, mut b: usize) -> (usize, usize) {
        let (mut last_a, mut last_b) = (None, None);
        let (mut length, mut turns) = (0, 0);
        while a != b {
            let (node, last) = if self.depth[a] >= self.depth[b] {
                (&mut a, &mut last_a)
            } else {
                (&mut b, &mut last_b)
            };
            let parent = self.parent[*node];
            let horizontal = *node / g.w == parent / g.w;
            if let Some(prev) = *last {
                turns += usize::from(prev != horizontal);
            }
            *last = Some(horizontal);
            *node = parent;
            length += 1;
        }
        if let (Some(left), Some(right)) = (last_a, last_b) {
            turns += usize::from(left != right);
        }
        (length, turns)
    }
}
